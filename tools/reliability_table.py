"""Post-hoc (protocol 0E5, labelled so): does the lowest reliability predict when the corrected set calibrates?
Reads results/0G_calib.csv (E4, A, B at all noise levels) and results/0E5_calib.csv if present (E5, noise index 1).
Per system x degree x noise level: coverage (estimated sigma) and the median and 10th percentile of the lowest
reliability across seeds. Writes results/reliability_table.csv and figures/fig_reliability.png.
Usage: python tools/reliability_table.py
"""
import os, csv
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RES = os.path.join(ROOT, 'results')
GATE = set(range(100, 200)); NOISE = {0: '0.5 %', 1: '2 %', 2: '5 %'}


def rows():
    out = []
    g = list(csv.DictReader(open(os.path.join(RES, '0G_calib.csv'))))
    for key in sorted({x['key'] for x in g}):
        for ni in (0, 1, 2):
            for d in sorted({int(x['degree']) for x in g if x['key'] == key}):
                rr = [x for x in g if x['key'] == key and int(x['noise_idx']) == ni and int(x['degree']) == d and int(x['seed']) in GATE]
                if rr:
                    rel = np.array([float(x['est_min_reliability']) for x in rr])
                    out.append(dict(system=key, noise=NOISE[ni], degree=d, n=len(rr), covered=sum(x['est_covered'] == 'True' for x in rr),
                                    rel_median=float(np.median(rel)), rel_p10=float(np.quantile(rel, 0.1))))
    p = os.path.join(RES, '0E5_calib.csv')
    if os.path.exists(p):
        e = list(csv.DictReader(open(p)))
        for d in sorted({int(x['degree']) for x in e}):
            rr = [x for x in e if int(x['degree']) == d and int(x['seed']) in GATE]
            rel = np.array([float(x['est_min_reliability']) for x in rr])
            out.append(dict(system='E5', noise='2 %', degree=d, n=len(rr), covered=sum(x['est_covered'] == 'True' for x in rr),
                            rel_median=float(np.median(rel)), rel_p10=float(np.quantile(rel, 0.1))))
    return out


def main():
    R = rows()
    with open(os.path.join(RES, 'reliability_table.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(R[0])); w.writeheader(); w.writerows(R)
    for r in R:
        print(f"{r['system']} {r['noise']} d={r['degree']}: covered {r['covered']}/{r['n']}, lowest reliability median {r['rel_median']:.3f} (p10 {r['rel_p10']:.3f})")
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'xtick.labelsize': 6, 'ytick.labelsize': 6, 'legend.fontsize': 7,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(figsize=(3.4, 2.6), constrained_layout=True)
    cols = {'A': '0.55', 'B': '0.3', 'E4': '#2c6fb3', 'E5': '#e08214'}
    for s in cols:
        rr = [r for r in R if r['system'] == s]
        if rr:
            ax.scatter([r['rel_median'] for r in rr], [r['covered'] / r['n'] for r in rr], s=14, color=cols[s], label=s, zorder=3)
    ax.axhline(0.9, color='0.6', lw=0.6, ls='--'); ax.text(-0.55, 0.915, 'gate 90 %', fontsize=6, color='0.4')
    ax.set_xlabel('median lowest reliability across seeds'); ax.set_ylabel('coverage (of 100 seeds)')
    ax.set_title('Coverage tracks the weakest direction', loc='left', fontsize=8); ax.legend(frameon=False, loc='lower right')
    ax.margins(0.05)
    fig.savefig(os.path.join(ROOT, 'figures', 'fig_reliability.png'), dpi=300)


if __name__ == '__main__':
    main()
