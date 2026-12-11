"""Figure for protocol AU (paper/figures/fig_AU.png).

(a) share of accurate-but-not-exact published models with a verified law violation, against the domain factor
    k (1 = the data box), Feynman and Strogatz, 95% cluster-bootstrap intervals;
(b) the same share at k = 2 by method;
(c) the most accurate model with a verified SIGN violation at k = 2 (chosen by that rule), against its true
    formula along the segment from the centre of the data box through the violation.

Usage: python paper/make_audit_fig.py   (after src/run_AU.py and src/analyze_AU.py; AU_CACHE as for those)
"""
import os
import sys
import json
import glob
import numpy as np
import pandas as pd
import sympy as sp
import matplotlib
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from audit_problems import load_problems          # noqa: E402
from audit_parse import parse_model                # noqa: E402
from audit_check import NP_MODULES                 # noqa: E402

RES = os.path.join(ROOT, 'results')
CACHE = os.environ.get('AU_CACHE', os.path.join(ROOT, '.cache'))
TAU = 0.01
FOCAL, OTHER, DATA = '#0d7680', '#990f3d', '#d9d9d9'
YLABEL = {'feynman_II_38_3': 'force F = YAx/d'}


def example_row():
    df = pd.read_feather(os.path.join(CACHE, 'srbench_ground-truth_results.feather'),
                         columns=['dataset', 'algorithm', 'symbolic_model', 'symbolic_solution', 'target_noise'])
    df['i'] = np.arange(len(df))
    pa = pd.read_csv(os.path.join(RES, 'AU_parse.csv.gz'))
    df = df.merge(pa, on='i')
    laws = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(RES, 'AU_laws_*.csv.gz')))])
    v = laws[(laws.status == 'ok') & (laws.kind == 'SIGN') & (laws.k.astype(float) == 2.0) & (laws.q_norm < -TAU)]
    cand = df[df.i.isin(v.i) & (df.status == 'ok') & (df.r2 >= 0.999) & (df.finite_frac == 1.0)
              & ~df.symbolic_solution.fillna(False).astype(bool)]
    best = cand.sort_values(['r2', 'i'], ascending=[False, True]).iloc[0]
    w = v[v.i == best.i].sort_values('q_norm').iloc[0]
    return best, w


def draw(fig_path, final_w=6.3):
    T = pd.read_csv(os.path.join(RES, 'AU_shares.csv'))
    Mt = pd.read_csv(os.path.join(RES, 'AU_methods.csv'))
    fig = plt.figure(figsize=(final_w, 4.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.0], height_ratios=[1, 1], hspace=0.62, wspace=0.62)
    axa = fig.add_subplot(gs[0, 0])
    axc = fig.add_subplot(gs[1, 0])
    axb = fig.add_subplot(gs[:, 1])
    # (a)
    for grp, col, mk in (('Feynman', FOCAL, 'o'), ('Strogatz', OTHER, 's')):
        d = T[(T.population == 'A') & (T.group == grp) & (T.tau == TAU)].sort_values('k')
        axa.errorbar(d.k, d.share, yerr=[d.share - d.ci_lo, d.ci_hi - d.share], color=col, marker=mk, ms=4,
                     lw=1.4, capsize=2, label=grp)
    axa.legend(loc='lower right', frameon=False)
    axa.set_xscale('log')
    axa.set_xticks([1, 1.5, 2, 4])
    axa.set_xticklabels(['1 (data)', '1.5', '2', '4'])
    axa.minorticks_off()
    axa.set_xlim(0.9, 4.6)
    axa.set_ylim(0, 1)
    axa.set_xlabel('domain factor k')
    axa.set_ylabel('models with a violation')
    axa.set_title('More models break a law beyond the data', loc='left')
    # (b)
    Mt = Mt[Mt.n >= 1].sort_values('share')
    y = np.arange(len(Mt))
    axb.errorbar(Mt.share, y, xerr=[Mt.share - Mt.ci_lo, Mt.ci_hi - Mt.share], fmt='o', color=FOCAL, ms=4,
                 capsize=2, lw=1.2)
    axb.set_yticks(y)
    axb.set_yticklabels([f'{m} ({n})' for m, n in zip(Mt.method, Mt.n)])
    axb.set_xlim(0, 1)
    axb.set_xlabel('models with a violation at k = 2')
    axb.set_title('Every method, accurate models only', loc='left')
    # (c)
    best, w = example_row()
    probs = load_problems(os.path.join(CACHE, 'pmlb'))
    P = probs[best.dataset]
    e, syms = parse_model(best.symbolic_model, P.features, best.algorithm)
    f_m = sp.lambdify(syms, e, NP_MODULES)
    x_w = np.array(json.loads(w.witness))
    b1 = P.box(1.0)
    c = np.array([0.5 * (lo + hi) for lo, hi in b1])
    t = np.linspace(0, 1.0, 400)
    X = c[None, :] + t[:, None] * (x_w - c)[None, :]
    with np.errstate(all='ignore'):
        yt = np.asarray(P.fnum(*[X[:, j] for j in range(X.shape[1])]), float) * np.ones(len(t))
        ym = np.real(np.asarray(f_m(*[X[:, j] for j in range(X.shape[1])]))) * np.ones(len(t))
    inside = np.all([(X[:, j] >= b1[j][0]) & (X[:, j] <= b1[j][1]) for j in range(X.shape[1])], axis=0)
    t_in = t[inside].max() if inside.any() else 0
    axc.axvspan(0, t_in, color=DATA, lw=0, zorder=0)
    axc.text(t_in / 2, 0.97, 'data box', transform=axc.get_xaxis_transform(), ha='center', va='top',
             fontsize=matplotlib.rcParams['legend.fontsize'], color='0.3')
    axc.axhline(0, color='0.4', lw=0.6, zorder=1)
    axc.plot(t, yt, color='0.15', lw=1.6, label='true formula')
    axc.plot(t, ym, color=OTHER, lw=1.4, ls='--', label=f'{best.algorithm} model')
    axc.plot([1], [ym[-1]], 'o', color=OTHER, ms=4)
    axc.annotate(f'model {ym[-1]:.0f}, truth +{yt[-1]:.2g}', (1, ym[-1]), xytext=(-8, 4), textcoords='offset points',
                 ha='right', va='bottom', fontsize=matplotlib.rcParams['legend.fontsize'], color=OTHER)
    lo_, hi_ = np.nanmin(np.r_[yt, ym]), np.nanmax(np.r_[yt, ym])
    axc.set_ylim(lo_ - 0.08 * (hi_ - lo_), hi_ + 0.30 * (hi_ - lo_))
    axc.set_xlabel('position along the segment to the violation')
    axc.set_ylabel(YLABEL.get(best.dataset, best.dataset.replace('feynman_', '').replace('_', '.')))
    axc.set_xlim(0, 1.0)
    axc.legend(loc='center left', frameon=False)
    axc.set_title('R$^2$ = 1 on the data, F < 0 outside', loc='left')
    for ax, letter in ((axa, 'a'), (axc, 'c'), (axb, 'b')):
        ax.text(-0.22 if ax is not axb else -0.5, 1.06, letter, transform=ax.transAxes, fontweight='bold',
                va='bottom', ha='left')
    fig.savefig(fig_path)
    return fig, dict(example=best.dataset, method=best.algorithm, r2=float(best.r2), noise=float(best.target_noise),
                     witness=x_w.tolist(), q_norm=float(w.q_norm), data_box=b1, t_in=float(t_in))


if __name__ == '__main__':
    out = os.path.join(HERE, 'figures', 'fig_AU.png')
    fig, info = draw(out)
    print(json.dumps(info, default=float))
