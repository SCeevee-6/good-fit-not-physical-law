"""Protocol AU analysis: populations, the predictions P1-P5, descriptive tables.

Usage: python src/analyze_AU.py
Inputs: CACHE/srbench_ground-truth_results.feather, results/AU_parse.csv.gz, results/AU_laws.csv.gz,
results/AU_mined_laws.json. Outputs: results/AU_summary.json, results/AU_*.csv.
"""
import os
import sys
import json
from fractions import Fraction as Fr
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
RES = os.path.join(ROOT, 'results')
CACHE = os.environ.get('AU_CACHE', os.path.join(ROOT, '.cache'))
SEED = 20261210
R2_MIN = 0.999
TAU = 0.01
KS = (1.0, 1.5, 2.0, 4.0)
TAUS = (0.0, 0.01, 0.1)
NBOOT = 2000


def load():
    df = pd.read_feather(os.path.join(CACHE, 'srbench_ground-truth_results.feather'),
                         columns=['dataset', 'algorithm', 'random_state', 'target_noise', 'data_group',
                                  'symbolic_solution', 'r2_test', 'model_size'])
    df['i'] = np.arange(len(df))
    pa = pd.read_csv(os.path.join(RES, 'AU_parse.csv.gz'))
    df = df.merge(pa, on='i', how='left')
    df['accurate'] = (df.status == 'ok') & (df.r2 >= R2_MIN) & (df.finite_frac == 1.0)
    df['exact'] = df.symbolic_solution.fillna(False).astype(bool)
    import glob
    laws = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(RES, 'AU_laws_*.csv.gz')))],
                     ignore_index=True)
    mined = json.load(open(os.path.join(RES, 'AU_mined_laws.json')))
    return df, laws, mined


def violation_table(df, laws, mined):
    """One row per (model, k): has_laws, violated at each tau, by kind."""
    lw = laws[laws.status == 'ok'].copy()
    lw['k'] = lw['k'].astype(float)
    rows = []
    for k in KS:
        probs_k = {n for n, L in mined.items() if any(float(law['k']) == k for law in L['laws'])}
        sub = lw[lw.k == k]
        g = sub.groupby('i')
        agg = {}
        for t in TAUS:
            agg[f'v_{t}'] = g.q_norm.apply(lambda s, t=t: bool((s < -t).any()))
        for kind in ('SIGN', 'MONO', 'FACE'):
            sk = sub[sub.kind == kind].groupby('i').q_norm
            agg[f'has_{kind}'] = sk.apply(lambda s: True)
            agg[f'v_{kind}'] = sk.apply(lambda s: bool((s < -TAU).any()))
        A = pd.DataFrame(agg)
        A['k'] = k
        A['i'] = A.index
        A['problem_has_laws'] = True
        rows.append(A.reset_index(drop=True))
        # models checked on problems that have laws at k but whose check failed are kept out (reported)
        _ = probs_k
    V = pd.concat(rows, ignore_index=True)
    return V


def cluster_boot(d, col, rng, nboot=NBOOT):
    """95% interval for the mean of boolean col, resampling problems."""
    groups = [g[col].to_numpy(bool) for _, g in d.groupby('dataset')]
    if not groups:
        return (np.nan, np.nan)
    sums = np.array([g.sum() for g in groups], float)
    ns = np.array([len(g) for g in groups], float)
    idx = rng.integers(0, len(groups), (nboot, len(groups)))
    est = sums[idx].sum(1) / ns[idx].sum(1)
    return float(np.quantile(est, 0.025)), float(np.quantile(est, 0.975))


def auroc(score_pos, score_neg):
    """P(score of a negative-class item > score of a positive-class item) + ties/2, by ranks.
    Here 'positive' = violator; the score is R^2; AUROC = P(R2_nonviolator > R2_violator)."""
    a = np.asarray(score_pos, float)
    b = np.asarray(score_neg, float)
    if len(a) == 0 or len(b) == 0:
        return float('nan')
    allv = np.concatenate([a, b])
    ranks = pd.Series(allv).rank(method='average').to_numpy()
    rb = ranks[len(a):].sum()
    return float((rb - len(b) * (len(b) + 1) / 2) / (len(a) * len(b)))


def frac(num, den):
    return Fr(int(num), int(den)) if den else None


def main():
    rng = np.random.default_rng(SEED)
    df, laws, mined = load()
    V = violation_table(df, laws, mined)
    M = V.merge(df, on='i', how='left')
    out = {}
    # ---- counts
    out['rows'] = int(len(df))
    out['parse_status'] = df.status.value_counts().to_dict()
    out['accurate'] = int(df.accurate.sum())
    out['accurate_by_group'] = df[df.accurate].groupby('data_group').size().to_dict()
    out['law_check_status'] = laws.drop_duplicates('i').status.value_counts().to_dict()
    # parser fidelity: at target noise 0, does my accuracy call agree with SRBench's own test R^2 >= 0.999?
    z = df[df.target_noise == 0.0]
    mine, theirs = z.accurate, z.r2_test >= R2_MIN
    out['fidelity_noise0'] = dict(rows=int(len(z)), both=int((mine & theirs).sum()), srbench_only=int((~mine & theirs).sum()),
                                  mine_only=int((mine & ~theirs).sum()), neither=int((~mine & ~theirs).sum()))
    pops = {'A': M[M.accurate & ~M.exact], 'X': M[M.accurate & M.exact]}
    # ---- shares by group x k x tau
    tab = []
    for pname, P in pops.items():
        for grp in ('Feynman', 'Strogatz'):
            for k in KS:
                d = P[(P.data_group == grp) & (P.k == k)]
                for t in TAUS:
                    n, v = len(d), int(d[f'v_{t}'].sum())
                    lo, hi = cluster_boot(d, f'v_{t}', rng) if n else (np.nan, np.nan)
                    tab.append(dict(population=pname, group=grp, k=k, tau=t, n_models=n, n_violating=v,
                                    share=v / n if n else np.nan, ci_lo=lo, ci_hi=hi,
                                    n_problems=int(d.dataset.nunique())))
    T = pd.DataFrame(tab)
    T.to_csv(os.path.join(RES, 'AU_shares.csv'), index=False)
    A2 = pops['A'][pops['A'].k == 2.0]
    X2 = pops['X'][pops['X'].k == 2.0]
    # ---- P1
    p1 = {}
    for grp in ('Feynman', 'Strogatz'):
        d = A2[A2.data_group == grp]
        f = frac(d[f'v_{TAU}'].sum(), len(d))
        p1[grp] = dict(n=len(d), violating=int(d[f'v_{TAU}'].sum()), share=float(f) if f is not None else None,
                       held=bool(f is not None and f >= Fr(1, 4)))
    out['P1'] = p1
    # ---- P2: same models (problems with laws at both k = 1 and k = 2), each level's own laws
    p2 = {}
    A1 = pops['A'][pops['A'].k == 1.0]
    for grp in ('Feynman', 'Strogatz'):
        d1 = A1[A1.data_group == grp].set_index('i')
        d2 = A2[A2.data_group == grp].set_index('i')
        common = d1.index.intersection(d2.index)
        v1, v2 = int(d1.loc[common, f'v_{TAU}'].sum()), int(d2.loc[common, f'v_{TAU}'].sum())
        n = len(common)
        f1, f2 = frac(v1, n), frac(v2, n)
        p2[grp] = dict(n=n, share_k1=float(f1) if f1 is not None else None,
                       share_k2=float(f2) if f2 is not None else None,
                       held=bool(f1 is not None and f2 is not None and f1 <= f2 / 4))
    out['P2'] = p2
    # ---- P3
    viol = A2[A2[f'v_{TAU}']]
    non = A2[~A2[f'v_{TAU}']]
    au = auroc(viol.r2, non.r2)
    out['P3'] = dict(n_violating=len(viol), n_not=len(non), auroc_r2=au, held=bool(au <= 0.70))
    out['P3_extra'] = dict(auroc_complexity_for_violation=auroc(-viol.complexity, -non.complexity),
                           auroc_srbench_r2_test=auroc(viol.r2_test, non.r2_test))
    # ---- P4
    meth = []
    for alg, d in A2.groupby('algorithm'):
        n, v = len(d), int(d[f'v_{TAU}'].sum())
        lo, hi = cluster_boot(d, f'v_{TAU}', rng)
        meth.append(dict(method=alg, n=n, violating=v, share=v / n if n else np.nan, ci_lo=lo, ci_hi=hi,
                         n_feynman=int((d.data_group == 'Feynman').sum()),
                         n_strogatz=int((d.data_group == 'Strogatz').sum())))
    Mt = pd.DataFrame(meth).sort_values('share', ascending=False)
    Mt.to_csv(os.path.join(RES, 'AU_methods.csv'), index=False)
    big = Mt[Mt.n >= 30]
    out['P4'] = dict(methods_with_30=int(len(big)),
                     min_share=float(big.share.min()) if len(big) else None,
                     held=bool(len(big) and all(Fr(int(r.violating), int(r.n)) >= Fr(1, 10)
                                                for r in big.itertuples())))
    # ---- P5
    f5 = frac(X2[f'v_{TAU}'].sum(), len(X2))
    out['P5'] = dict(n=len(X2), violating=int(X2[f'v_{TAU}'].sum()), share=float(f5) if f5 is not None else None,
                     held=bool(f5 is not None and f5 <= Fr(1, 20)))
    # ---- descriptive: by law type
    kinds = {}
    for kind in ('SIGN', 'MONO', 'FACE'):
        d = A2[A2[f'has_{kind}'].fillna(False).astype(bool)]
        kinds[kind] = dict(n=len(d), violating=int(d[f'v_{kind}'].fillna(False).astype(bool).sum()),
                           share=float(d[f'v_{kind}'].fillna(False).astype(bool).mean()) if len(d) else None)
    out['by_kind_k2'] = kinds
    # ---- by noise
    out['by_noise_k2'] = {str(nz): dict(n=len(d), share=float(d[f'v_{TAU}'].mean()))
                          for nz, d in A2.groupby('target_noise')}
    # ---- witnesses: where are the violations at k = 2?
    lw = laws[(laws.status == 'ok') & (laws.k.astype(float) == 2.0) & (laws.q_norm < -TAU)]
    lw = lw[lw.i.isin(A2.i)]
    nf = lw[lw.kind != 'FACE']
    out['witness_k2'] = dict(violating_law_checks=len(lw), non_face=len(nf),
                             inside_data_box=int(nf.inside_data_box.fillna(False).astype(bool).sum()),
                             face=int((lw.kind == 'FACE').sum()))
    with open(os.path.join(RES, 'AU_summary.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
    print(T[(T.population == 'A') & (T.tau == TAU)].to_string(index=False))
    print(Mt.to_string(index=False))


if __name__ == '__main__':
    sys.exit(main())
