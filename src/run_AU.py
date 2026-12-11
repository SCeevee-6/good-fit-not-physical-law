"""Protocol AU runner: audit SRBench's published ground-truth models for physical laws.

Stages (each resumable, outputs under results/ and the cache folder):
  mine   laws the true formulas provably obey on each domain  -> results/AU_mined_laws.json
  gate   AU0: the truth never violates its laws; planted violations are found -> results/AU_gate.json
  parse  parse every published model (SRBench parser without rounding), R^2 against the truth on the data
         box                                                   -> results/AU_parse.csv.gz, cache/AU_exprs.pkl
  laws   search and verify every law on every domain for every accurate model
                                                               -> results/AU_laws.csv.gz

Usage: python src/run_AU.py <stage> [workers]
Inputs: CACHE/srbench_ground-truth_results.feather and CACHE/pmlb/ (tools/fetch_AU_data.py), CACHE set by
the AU_CACHE environment variable (default: .cache in the repo root).
"""
import os
import sys
import ast
import json
import time
import pickle
import signal
import traceback
import numpy as np
import pandas as pd
import sympy as sp
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from audit_problems import load_problems, mine_laws, rms              # noqa: E402
from audit_parse import parse_model, guards, complexity, clean_model_string  # noqa: E402
from audit_check import Model, search, NP_MODULES, real_part          # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, '..'))
RES = os.path.join(ROOT, 'results')
CACHE = os.environ.get('AU_CACHE', os.path.join(ROOT, '.cache'))
FEATHER = os.path.join(CACHE, 'srbench_ground-truth_results.feather')
PMLB = os.path.join(CACHE, 'pmlb')
SEED = 20261210
R2_MIN = 0.999
TAUS = (0.0, 0.01, 0.1)
PARSE_TIMEOUT = 30
PREFILTER = 0.99            # numeric R^2 below this skips the sympy parse (the model cannot reach 0.999)
LAW_TIMEOUT = 300


class Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise Timeout()


def problems():
    return load_problems(PMLB)


def data_points(P):
    rng = np.random.default_rng([SEED, sum(map(ord, P.name))])
    return P.data_points(rng)


# ------------------------------------------------------------------------------------------------ mine
def stage_mine():
    probs = problems()
    out = {}
    for name, P in probs.items():
        L = mine_laws(P, np.random.default_rng(SEED))
        L['domains'] = {str(k): v for k, v in L['domains'].items()}
        out[name] = L
    with open(os.path.join(RES, 'AU_mined_laws.json'), 'w') as fh:
        json.dump(out, fh, indent=0, default=float)
    n = sum(1 for L in out.values() for law in L['laws'] if law['k'] == 2.0)
    print('mined; laws at k = 2:', n)


def load_mined():
    with open(os.path.join(RES, 'AU_mined_laws.json')) as fh:
        return json.load(fh)


# ------------------------------------------------------------------------------------------------ checks
def check_model(P, laws, expr, seed):
    """All laws on all domains for one model. Returns list of rows."""
    M = Model(expr, P.syms, guards(expr))
    rows = []
    for li, law in enumerate(laws):
        vi = P.features.index(law['var']) if law['var'] else None
        if law['kind'] == 'FACE':
            r = search(M, 'FACE', None, 1, law['face_domain'], seed + li, fixed=(vi, 0.0))
        else:
            r = search(M, law['kind'], vi, law['sign'], P.box(law['k']), seed + li)
        qn = None if r['q_mp'] is None else r['q_mp'] / law['scale']
        inside = None
        if r['x'] is not None and law['kind'] != 'FACE':
            b1 = P.box(1.0)
            inside = bool(all(b1[j][0] - 1e-12 <= r['x'][j] <= b1[j][1] + 1e-12 for j in range(len(b1))))
        rows.append(dict(law=li, kind=law['kind'], var=law['var'], sign=law['sign'], k=law['k'],
                         q_norm=qn, q_num=None if not np.isfinite(r['q']) else r['q'] / law['scale'],
                         n_valid=r['n_valid'], witness=json.dumps(r['x']) if r['x'] is not None else '',
                         inside_data_box=inside))
    return rows


def planted(P, law, kappa=1e-3):
    b1 = P.box(1.0)
    Xd = data_points(P)
    Sf = rms(np.asarray(P.fnum(*[Xd[:, i] for i in range(len(P.syms))]), float))
    idx = range(len(P.syms)) if law['kind'] in ('SIGN', 'FACE') else [P.features.index(law['var'])]
    terms = []
    for i in idx:
        c, h = 0.5 * (b1[i][0] + b1[i][1]), 0.5 * (b1[i][1] - b1[i][0])
        terms.append(((P.syms[i] - c) / h) ** 12)
    return P.f - law['sign'] * kappa * Sf * sp.Add(*terms) / len(terms)


def r2_on_data(P, expr):
    Xd = data_points(P)
    cols = [Xd[:, i] for i in range(Xd.shape[1])]
    yt = np.asarray(P.fnum(*cols), float) * np.ones(len(Xd))
    f = sp.lambdify(P.syms, expr, NP_MODULES)
    with np.errstate(all='ignore'):
        ym, fin = real_part(f(*cols), len(Xd))
    if not fin.all():
        return float('nan'), float(fin.mean())
    return float(1 - np.sum((ym - yt) ** 2) / np.sum((yt - yt.mean()) ** 2)), 1.0


def stage_gate():
    probs = problems()
    mined = load_mined()
    res = dict(truth_checks=0, truth_violations=0, planted=0, planted_found=0, planted_inaccurate=0,
               missed=[])
    for name, L in mined.items():
        P = probs[name]
        if not L['laws']:
            continue
        rows = check_model(P, L['laws'], P.f, SEED)
        for r in rows:
            res['truth_checks'] += 1
            if r['q_norm'] is not None and r['q_norm'] < -0.01:
                res['truth_violations'] += 1
        for li, law in enumerate(L['laws']):
            if law['k'] != 2.0:
                continue
            e = planted(P, law)
            r2, _ = r2_on_data(P, e)
            res['planted'] += 1
            res['planted_inaccurate'] += int(not (r2 >= R2_MIN))
            rr = check_model(P, [law], e, SEED + 1000 + li)[0]
            hit = rr['q_norm'] is not None and rr['q_norm'] < -0.01
            res['planted_found'] += int(hit)
            if not hit:
                res['missed'].append([name, law['kind'], law['var']])
    res['pass'] = (res['truth_violations'] == 0) and (res['planted_found'] >= 0.95 * res['planted']) \
        and (res['planted_inaccurate'] == 0)
    with open(os.path.join(RES, 'AU_gate.json'), 'w') as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'missed'}))


# ------------------------------------------------------------------------------------------------ parse
_P = None


def _init():
    global _P
    _P = problems()
    signal.signal(signal.SIGALRM, _alarm)
    sys.setrecursionlimit(20000)          # MRGP strings nest deeply


def _reduce(f):
    def g(*a):
        out = a[0]
        for b in a[1:]:
            out = f(out, b)
        return out
    return g


class _PowCall(ast.NodeTransformer):
    def visit_BinOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.Pow):
            return ast.Call(func=ast.Name('_pow', ast.Load()), args=[node.left, node.right], keywords=[])
        return node


def _pow(a, b):
    b_int = np.all(np.asarray(b) == np.round(np.asarray(b)))
    with np.errstate(all='ignore'):
        return np.power(a, b) if b_int else np.power(np.abs(a), b)


NUMERIC = {'add': _reduce(np.add), 'mul': _reduce(np.multiply), 'sub': lambda x, y: x - y,
           'div': lambda x, y: x / y, 'square': lambda x: x ** 2, 'cube': lambda x: x ** 3, 'quart': lambda x: x ** 4,
           'PLOG': lambda x, b=None: np.log(np.abs(x)) if b is None else np.log(np.abs(x)) / np.log(b),
           'PLOG10': lambda x: np.log10(np.abs(x)), 'PSQRT': lambda x: np.sqrt(np.abs(x)),
           'AQ': lambda a, b: a / np.sqrt(1 + b ** 2), 'max': _reduce(np.maximum), 'min': _reduce(np.minimum),
           'Max': _reduce(np.maximum), 'Min': _reduce(np.minimum), 'sin': np.sin, 'cos': np.cos, 'tan': np.tan,
           'exp': np.exp, 'tanh': np.tanh, 'sinh': np.sinh, 'cosh': np.cosh, 'abs': np.abs, 'Abs': np.abs,
           'cot': lambda x: 1 / np.tan(x), 'atan': np.arctan, 'arctan': np.arctan, '_pow': _pow,
           '__builtins__': {}}


def numeric_r2(P, model_str, alg):
    """Fast pre-filter: evaluate the cleaned string with numpy (same protected semantics as the sympy model).
    Returns R^2 on the data box, or None if the string cannot be evaluated this way."""
    try:
        s = clean_model_string(model_str, P.features, alg)
        tree = _PowCall().visit(ast.parse(s, mode='eval'))
        ast.fix_missing_locations(tree)
        code = compile(tree, '<model>', 'eval')
        Xd = data_points(P)
        env = dict(NUMERIC)
        env.update({f: Xd[:, j] for j, f in enumerate(P.features)})
        with np.errstate(all='ignore'):
            ym, fin = real_part(eval(code, env), len(Xd))
            yt = np.asarray(P.fnum(*[Xd[:, j] for j in range(Xd.shape[1])]), float) * np.ones(len(Xd))
            if not fin.all():
                return float('nan'), float(fin.mean())
            return float(1 - np.sum((ym - yt) ** 2) / np.sum((yt - yt.mean()) ** 2)), 1.0
    except Exception:
        return None


def _parse_one(item):
    i, ds, alg, model_str = item
    P = _P[ds]
    out = dict(i=i, status='', r2=np.nan, finite_frac=np.nan, complexity=-1, srepr='')
    signal.alarm(PARSE_TIMEOUT)
    try:
        if not isinstance(model_str, str) or not model_str.strip():
            out['status'] = 'empty'
            return out
        pre = numeric_r2(P, model_str, alg)
        if pre is not None and not (pre[0] >= PREFILTER):          # NaN or below: cannot be accurate
            out['status'], out['r2'], out['finite_frac'] = 'ok_numeric', pre[0], pre[1]
            return out
        e, _ = parse_model(model_str, P.features, alg)
        if e.free_symbols - set(P.syms):
            out['status'] = 'unknown_symbols'
            return out
        out['complexity'] = complexity(e)
        out['r2'], out['finite_frac'] = r2_on_data(P, e)
        out['status'] = 'ok'
        out['srepr'] = sp.srepr(e)
    except Timeout:
        out['status'] = 'timeout'
    except Exception as ex:
        out['status'] = 'error:' + type(ex).__name__
    finally:
        signal.alarm(0)
    return out


def stage_parse(workers):
    df = pd.read_feather(FEATHER, columns=['dataset', 'algorithm', 'symbolic_model'])
    items = [(i, r.dataset, r.algorithm, r.symbolic_model) for i, r in enumerate(df.itertuples())]
    items.sort(key=lambda it: (it[2] == 'MRGP', it[0]))      # MRGP's long strings parse slowest: last
    part = os.path.join(CACHE, 'AU_parse_partial.pkl')
    outs = pickle.load(open(part, 'rb')) if os.path.exists(part) else []
    seen = {o['i'] for o in outs}
    items = [it for it in items if it[0] not in seen]
    print('to parse', len(items), 'already', len(outs), flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        for k, o in enumerate(ex.map(_parse_one, items, chunksize=32)):
            outs.append(o)
            if (k + 1) % 2000 == 0:
                pickle.dump(outs, open(part, 'wb'))
                print(f'parsed {k + 1}/{len(items)} in {time.time() - t0:.0f} s', flush=True)
    pickle.dump(outs, open(part, 'wb'))
    od = pd.DataFrame(outs).sort_values('i')
    exprs = {int(r.i): r.srepr for r in od.itertuples() if r.status == 'ok' and r.r2 >= R2_MIN}
    with open(os.path.join(CACHE, 'AU_exprs.pkl'), 'wb') as fh:
        pickle.dump(exprs, fh)
    od.drop(columns=['srepr']).to_csv(os.path.join(RES, 'AU_parse.csv.gz'), index=False)
    print('parse done', od.status.value_counts().to_dict(), 'accurate', len(exprs), f'{time.time() - t0:.0f} s')


# ------------------------------------------------------------------------------------------------ laws
_M = None


def _init_laws():
    global _P, _M
    _P = problems()
    _M = load_mined()
    signal.signal(signal.SIGALRM, _alarm)


LEVELS = tuple(float(x) for x in os.environ.get('AU_LEVELS', '1,1.5,2,4').split(','))
TAG = os.environ.get('AU_LEVELS', 'all').replace(',', '_').replace('.', 'p')


def _laws_one(item):
    i, ds, sre = item
    P = _P[ds]
    laws = [law for law in _M[ds]['laws'] if float(law['k']) in LEVELS]
    if not laws:
        return i, [], 'no_laws'
    signal.alarm(LAW_TIMEOUT)
    try:
        e = sp.sympify(eval(sre, sp.__dict__.copy()))
        rows = check_model(P, laws, e, SEED + i)
        return i, rows, 'ok'
    except Timeout:
        return i, [], 'timeout'
    except Exception as ex:
        return i, [], 'error:' + type(ex).__name__ + ':' + str(ex)[:80]
    finally:
        signal.alarm(0)


def stage_laws(workers):
    df = pd.read_feather(FEATHER, columns=['dataset'])
    with open(os.path.join(CACHE, 'AU_exprs.pkl'), 'rb') as fh:
        exprs = pickle.load(fh)
    done_fp = os.path.join(CACHE, f'AU_laws_partial_{TAG}.pkl')
    done = {}
    if os.path.exists(done_fp):
        with open(done_fp, 'rb') as fh:
            done = pickle.load(fh)
    items = [(i, df.dataset.iloc[i], s) for i, s in exprs.items() if i not in done]
    print('models to check', len(items), 'already done', len(done), flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, initializer=_init_laws) as ex:
        futs = [ex.submit(_laws_one, it) for it in items]
        for k, fu in enumerate(as_completed(futs)):
            i, rows, st = fu.result()
            done[i] = (st, rows)
            if (k + 1) % 500 == 0:
                with open(done_fp, 'wb') as fh:
                    pickle.dump(done, fh)
                print(f'checked {k + 1}/{len(items)} in {time.time() - t0:.0f} s', flush=True)
    with open(done_fp, 'wb') as fh:
        pickle.dump(done, fh)
    flat = []
    for i, (st, rows) in done.items():
        if not rows:
            flat.append(dict(i=i, status=st))
        for r in rows:
            r = dict(r)
            r['i'], r['status'] = i, st
            flat.append(r)
    pd.DataFrame(flat).to_csv(os.path.join(RES, f'AU_laws_{TAG}.csv.gz'), index=False)
    print('laws done', len(done), f'{time.time() - t0:.0f} s')


if __name__ == '__main__':
    stage = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    try:
        {'mine': stage_mine, 'gate': stage_gate}[stage]() if stage in ('mine', 'gate') else \
            {'parse': stage_parse, 'laws': stage_laws}[stage](workers)
    except Exception:
        traceback.print_exc()
        sys.exit(1)
