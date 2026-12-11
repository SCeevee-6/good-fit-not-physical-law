"""Problems, domains and law mining for protocol AU (SRBench ground-truth problems).

A problem is a true formula f(v) with variables v and a data box B1 (Feynman: the stated sampling ranges;
Strogatz: the range of each state in the data). Domains B_k grow the data box by a factor k:
  - a variable that is a physical magnitude (every Feynman variable; Strogatz concentrations, populations,
    glider speed) goes to [lo / k, hi * k], or [0, hi * k] when lo = 0;
  - any other variable (angles, positions) goes to centre +- k * half-width.
Laws are mined from the truth on each domain and kept only where an interval branch-and-bound proves them:
  SIGN    f > 0 (or < 0) on the domain,
  MONO_i  df/dv_i > 0 (or < 0) on the domain,
  FACE_i  (Strogatz populations and concentrations) f_i >= 0 on the face v_i = 0, which keeps the state
          non-negative; fixed by hand for the six equations where it applies, checked on the truth.
"""
import os
import re
import glob
import yaml
import numpy as np
import sympy as sp
import pandas as pd
from sympy.parsing.sympy_parser import parse_expr

from audit_interval import prove_sign, prove_finite

K_LEVELS = (1.0, 1.5, 2.0, 4.0)
STROGATZ_NONNEG = {'bacres': ('x', 'y'), 'lv': ('x', 'y'), 'predprey': ('x', 'y'), 'glider': ('x',),
                   'barmag': (), 'shearflow': (), 'vdp': ()}
# FACE laws: equation index -> the variable whose face keeps that state non-negative
STROGATZ_FACE = {'bacres1': 'x', 'bacres2': 'y', 'lv1': 'x', 'lv2': 'y', 'predprey1': 'x', 'predprey2': 'y'}


class Problem:
    def __init__(self, name, group, features, truth_str, ranges, nonneg, data=None):
        self.name, self.group = name, group
        self.features = list(features)
        self.syms = [sp.Symbol(f, real=True) for f in self.features]
        local = {f: s for f, s in zip(self.features, self.syms)}
        local.update({'ln': sp.log, 'pi': sp.pi, 'cot': sp.cot})
        self.truth_str = truth_str
        self.f = sp.sympify(parse_expr(truth_str, local_dict=local))
        self.ranges = {f: tuple(map(float, ranges[f])) for f in self.features}
        self.nonneg = {f: bool(nonneg.get(f, False)) for f in self.features}
        self.data = data                                  # (n, m) array of states for Strogatz, else None
        self.fnum = sp.lambdify(self.syms, self.f, 'numpy')

    def box(self, k):
        out = []
        for f in self.features:
            lo, hi = self.ranges[f]
            if self.nonneg[f]:
                out.append((lo / k, hi * k) if lo > 0 else (0.0, hi * k))
            else:
                c, h = 0.5 * (lo + hi), 0.5 * (hi - lo)
                out.append((c - k * h, c + k * h))
        return out

    def data_points(self, rng, n=4096):
        if self.data is not None:
            return self.data
        b = self.box(1.0)
        return np.column_stack([rng.uniform(lo, hi, n) for lo, hi in b])


def load_problems(pmlb_dir):
    probs = {}
    for fp in sorted(glob.glob(os.path.join(pmlb_dir, '*.metadata.yaml'))):
        md = yaml.safe_load(open(fp))
        name = md['dataset']
        feats = [f['name'] for f in md['features']]
        lines = [ln.strip() for ln in md['description'].splitlines()]
        if name.startswith('feynman'):
            eq = [ln for ln in lines if '=' in ln and ' in [' not in ln][0]
            rhs = eq.split('=', 1)[1]
            rng_ = {}
            for ln in lines:
                m = re.match(r'^([A-Za-z_][A-Za-z0-9_]*)\s+in\s+\[([^,\]]+),([^\]]+)\]', ln)
                if m:
                    rng_[m.group(1)] = (float(m.group(2)), float(m.group(3)))
            probs[name] = Problem(name, 'Feynman', feats, rhs, rng_, {f: True for f in feats})
        elif name.startswith('strogatz'):
            eq = [ln for ln in lines if "'" in ln and '=' in ln][0]
            rhs = eq.split('=', 1)[1]
            X = pd.read_csv(os.path.join(pmlb_dir, name + '.tsv.gz'), sep='\t')
            data = X[feats].to_numpy(float)
            rng_ = {f: (float(X[f].min()), float(X[f].max())) for f in feats}
            sysname = re.sub(r'\d+$', '', name.replace('strogatz_', ''))
            nonneg = {f: (f in STROGATZ_NONNEG[sysname]) for f in feats}
            probs[name] = Problem(name, 'Strogatz', feats, rhs, rng_, nonneg, data=data)
    return probs


def rms(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return float(np.sqrt(np.mean(v ** 2))) if len(v) else float('nan')


def mine_laws(P, rng, max_boxes=40000):
    """Laws the truth provably obeys on each domain B_k. Returns dict with domain status and law list."""
    Xd = P.data_points(rng)
    cols = [Xd[:, i] for i in range(len(P.syms))]
    out = {'problem': P.name, 'domains': {}, 'laws': []}
    cand = [('SIGN', None, P.f)] + [('MONO', s.name, sp.diff(P.f, s)) for s in P.syms]
    scales = {}
    for kind, var, q in cand:
        qf = sp.lambdify(P.syms, q, 'numpy')
        with np.errstate(all='ignore'):
            vals = np.asarray(qf(*cols), float) * np.ones(len(Xd))
        scales[(kind, var)] = rms(vals)
    for k in K_LEVELS:
        box = P.box(k)
        fin = prove_finite(P.f, P.syms, box, max_boxes=max_boxes)
        out['domains'][k] = {'box': box, 'truth_finite': fin}
        if fin != 'proved':
            continue
        for kind, var, q in cand:
            if kind == 'MONO' and q == 0:
                continue
            qf = sp.lambdify(P.syms, q, 'numpy')
            ctr = [0.5 * (lo + hi) for lo, hi in box]
            with np.errstate(all='ignore'):
                v0 = float(np.asarray(qf(*[np.array([c]) for c in ctr])).ravel()[0])
            if not np.isfinite(v0) or v0 == 0:
                continue
            sign = 1 if v0 > 0 else -1
            st = prove_sign(q, P.syms, box, sign, max_boxes=max_boxes, fpoint=qf)
            if st == 'proved':
                out['laws'].append(dict(kind=kind, var=var, sign=sign, k=k, scale=scales[(kind, var)],
                                        expr=str(q)))
    # FACE laws (Strogatz populations / concentrations)
    short = P.name.replace('strogatz_', '')
    if short in STROGATZ_FACE:
        v = STROGATZ_FACE[short]
        iv = P.features.index(v)
        fface = P.f.subs(P.syms[iv], 0)
        sc = rms(np.asarray(P.fnum(*cols), float) * np.ones(len(Xd)))
        for k in K_LEVELS:
            box = P.box(k)
            other = [(0.0, box[j][1]) for j in range(len(P.syms)) if j != iv]
            osyms = [P.syms[j] for j in range(len(P.syms)) if j != iv]
            if fface == 0:
                st = 'zero'                         # truth is exactly 0 on the face: law holds with margin 0
            else:
                st = prove_sign(fface, osyms, other, 1, max_boxes=max_boxes,
                                fpoint=sp.lambdify(osyms, fface, 'numpy'))
            if st in ('proved', 'zero'):
                out['laws'].append(dict(kind='FACE', var=v, sign=1, k=k, scale=sc, expr=str(fface),
                                        face_domain=other))
    return out
