"""Numerical checks for docs/law_limit.md (unit L). Pass rules were fixed in that doc before the first run.

L1 Theorem 9, attainment: the plug-in rule's error equals Phi(-|z|) at points out along two rays.
L2 Theorem 9, the bound: six rules on the least-favourable pair (the true system A and its twin); the larger
   of the two error rates is >= Phi(-mu0 / sqrt K) for every rule.
L3 Proposition 11: the pointwise zone rule is beta-reliable, its certify and abstain rates respect the bounds,
   with equality at m = 0 and at m = 2 z_beta sqrt K.
D1 Demonstration (not a check of a theorem): agreement and error of bagged STLSQ (ensemble SINDy) on the pair.

Usage: python tools/check_law_limit.py [out_file]
"""
import os
import sys
import json
import time
import numpy as np
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'src'))
from systems import SYSTEMS          # noqa: E402
from lib import theta                # noqa: E402
from data import simulate_true       # noqa: E402
from sindy import stlsq              # noqa: E402

SEED = 20261210
N, SIGMA, DEG, N_TRAJ = 120, 0.1, 3, 6
BETA = 0.05
ZB = norm.ppf(1 - BETA)
R_LIN = 40000          # replicates for rules that are linear in y
R_STL = 1000           # replicates for STLSQ rules
N_BAG = 21             # bootstrap fits in the bagged rule (odd: no ties)
THRESH = 0.05          # STLSQ threshold
L1_TARGETS = np.linspace(0.2, 3.0, 8)
L2_BOUNDS = (0.15, 0.30, 0.45)
D1_BOUNDS = (0.30, 0.375, 0.45)
L3_RATIOS = (0.0, 0.5, 1.0, 1.5, 2.0, 2 * ZB, 2.5, 3.0, 4.0)
T_MAX, N_GRID = 60.0, 60001
RAYS = {'prey axis': np.array([1.0, 0.0]), 'predator axis': np.array([0.0, 1.0])}

OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


# ------------------------------------------------------------------------------------------------
# design and truth
# ------------------------------------------------------------------------------------------------
def make_design(rng):
    A = SYSTEMS['A']
    S = np.vstack([simulate_true(A, A.ic_train(rng))[1] for _ in range(N_TRAJ)])
    U = S[rng.choice(len(S), N, replace=False)]
    E = A.E(DEG)
    xi_x = A.true_Xi(DEG)[:, 0]                       # prey equation, degree-3 library
    return A, U, E, xi_x


def law_row(u, E):
    """Law 'x' <= 0 at u' written as a(u)' xi_x >= 0 with a(u) = -phi(u)."""
    return -theta(np.atleast_2d(u), E)


class Design:
    def __init__(self, U, E):
        self.U, self.E = U, E
        self.Th = theta(U, E)
        self.M = self.Th.T @ self.Th                      # Theta' Theta
        self.Minv = np.linalg.inv(self.M)
        self.p = self.Th.shape[1]

    def K(self, A):
        """K = sigma^2 a' (Theta'Theta)^-1 a for rows of A."""
        return SIGMA ** 2 * np.einsum('ij,ij->i', A, A @ self.Minv)

    def w(self, a):
        """Plug-in a' xi_hat = a' xi + w' e, with w = Theta (Theta'Theta)^-1 a."""
        return self.Th @ (self.Minv @ a)


def select_points(D, xi_x, c, e, targets, kind):
    """First point beyond the peak of z along the ray c + t e where z falls to the target (deterministic rule).
    kind 'z': targets are z values; kind 'bound': targets are Phi(-z) values."""
    t = np.linspace(0.0, T_MAX, N_GRID)
    P = c[None, :] + t[:, None] * e[None, :]
    A = law_row(P, D.E)
    mu = A @ xi_x
    K = D.K(A)
    z = mu / np.sqrt(K)
    pos = mu > 0
    # region where the law holds all the way out along the ray
    bad = np.where(~pos)[0]
    i0 = 0 if len(bad) == 0 else bad[-1] + 1
    if i0 >= len(t) - 2:
        return []
    ipk = i0 + int(np.argmax(z[i0:]))
    out = []
    for tg in targets:
        zt = tg if kind == 'z' else -norm.ppf(tg)
        if zt >= z[ipk]:
            out.append(None)
            continue
        j = ipk + int(np.argmax(z[ipk:] <= zt))
        if z[j] > zt:
            out.append(None)
            continue
        out.append(dict(t=float(t[j]), u=P[j].copy(), mu=float(mu[j]), K=float(K[j]), z=float(z[j]),
                        target=float(tg)))
    return out


# ------------------------------------------------------------------------------------------------
# rules: each returns the law margin estimate at u for a batch of target vectors Y (R, n)
# ------------------------------------------------------------------------------------------------
def linear_rules(D):
    lam_r = 1e-2 * np.trace(D.M) / D.p
    rules = {
        'plug-in (OLS)': np.linalg.solve(D.M, D.Th.T),
        'ridge': np.linalg.solve(D.M + lam_r * np.eye(D.p), D.Th.T),
        'Bayes, prior N(0, I)': np.linalg.solve(D.M + SIGMA ** 2 * np.eye(D.p), D.Th.T),
    }
    return rules                                      # coefficient maps xi_hat = H y


def gp_weights(D, u):
    U = D.U
    d2 = ((U[:, None, :] - U[None, :, :]) ** 2).sum(-1)
    ell = np.sqrt(np.median(d2[np.triu_indices(len(U), 1)]))
    Kuu = np.exp(-d2 / (2 * ell ** 2))
    ku = np.exp(-((U - u[None, :]) ** 2).sum(-1) / (2 * ell ** 2))
    return np.linalg.solve(Kuu + SIGMA ** 2 * np.eye(len(U)), ku)   # GP mean of x' at u = w' y


def stlsq_margin(Th, y, a):
    Xi = stlsq(Th, y[:, None], THRESH)
    return float(a @ Xi[:, 0])


def bag_margins(Th, y, a, rng):
    n = len(y)
    out = np.empty(N_BAG)
    for b in range(N_BAG):
        idx = rng.integers(0, n, n)
        out[b] = stlsq_margin(Th[idx], y[idx], a)
    return out


# ------------------------------------------------------------------------------------------------
def main(out_file):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    Asys, U, E, xi_x = make_design(rng)
    D = Design(U, E)
    c = U.mean(axis=0)
    say('# check_law_limit', 'seed', SEED, 'n', N, 'sigma', SIGMA, 'degree', DEG, 'p', D.p)
    say('design centre', np.round(c, 4).tolist(), 'state ranges', np.round(U.min(0), 3).tolist(),
        np.round(U.max(0), 3).tolist())
    ok_all = True
    record = {}

    # ---------------- L1 ----------------
    say('\n## L1 Theorem 9 attainment (plug-in error = Phi(-|z|))')
    ok1, rows = True, []
    for rname, e in RAYS.items():
        for pt in select_points(D, xi_x, c, e, L1_TARGETS, 'z'):
            if pt is None:
                ok1 = False
                say('  target not attained on', rname)
                continue
            a = law_row(pt['u'], E)[0]
            w = D.w(a)
            err = (pt['mu'] + SIGMA * (rng.standard_normal((R_LIN, N)) @ w)) < 0
            f = err.mean()
            pth = norm.cdf(-pt['z'])
            se = np.sqrt(pth * (1 - pth) / R_LIN)
            good = abs(f - pth) <= 4 * se + 1e-3
            ok1 &= good
            rows.append((rname, pt['t'], pt['z'], f, pth, good))
            say(f"  {rname:13s} t={pt['t']:7.3f} u=({pt['u'][0]:.3f},{pt['u'][1]:.3f}) z={pt['z']:.3f} "
                f"freq={f:.4f} Phi(-z)={pth:.4f} dev/SE={(f - pth) / se:+.2f} {'ok' if good else 'FAIL'}")
    say('L1', 'PASS' if ok1 else 'FAIL')
    ok_all &= ok1

    # ---------------- L2 ----------------
    say('\n## L2 Theorem 9 bound for six rules on the least-favourable pair')
    ok2 = True
    lin = linear_rules(D)
    l2pts = []
    for rname, e in RAYS.items():
        for pt in select_points(D, xi_x, c, e, L2_BOUNDS, 'bound'):
            if pt is None:
                ok2 = False
                say('  target not attained on', rname)
                continue
            pt['ray'] = rname
            l2pts.append(pt)
    for pt in l2pts:
        a = law_row(pt['u'], E)[0]
        K = pt['K']
        d = SIGMA ** 2 * (D.Minv @ a) / K                    # G^-1 a / K with G = Theta'Theta / sigma^2
        mu0 = pt['mu']
        pair = {'truth': xi_x, 'twin': xi_x - 2 * mu0 * d}
        bound = norm.cdf(-mu0 / np.sqrt(K))
        say(f"  point {pt['ray']} t={pt['t']:.3f} u=({pt['u'][0]:.3f},{pt['u'][1]:.3f}) mu0={mu0:.4f} "
            f"sqrtK={np.sqrt(K):.4f} bound={bound:.4f}  twin margin={a @ pair['twin']:.4f}  "
            f"max|twin-truth| coef={np.abs(pair['twin'] - xi_x).max():.4g}")
        res = {}
        Ys = {k: (D.Th @ v)[None, :] + SIGMA * rng.standard_normal((R_LIN, N)) for k, v in pair.items()}
        for name, H in lin.items():
            m = {k: Ys[k] @ (H.T @ a) for k in pair}
            res[name] = (np.mean(m['truth'] < 0), np.mean(m['twin'] >= 0), R_LIN)
        wgp = gp_weights(D, pt['u'])                        # GP predicts x'; law margin is -x'
        m = {k: -(Ys[k] @ wgp) for k in pair}
        res['Gaussian process (RBF)'] = (np.mean(m['truth'] < 0), np.mean(m['twin'] >= 0), R_LIN)
        for name in ('STLSQ', 'bagged STLSQ (ensemble SINDy)'):
            errs = {}
            for k, v in pair.items():
                Y = (D.Th @ v)[None, :] + SIGMA * rng.standard_normal((R_STL, N))
                if name == 'STLSQ':
                    mm = np.array([stlsq_margin(D.Th, y, a) for y in Y])
                else:
                    mm = np.array([np.median(bag_margins(D.Th, y, a, rng)) for y in Y])
                errs[k] = np.mean(mm < 0) if k == 'truth' else np.mean(mm >= 0)
            res[name] = (errs['truth'], errs['twin'], R_STL)
        for name, (et, ew, R) in res.items():
            se = np.sqrt(bound * (1 - bound) / R)
            good = max(et, ew) >= bound - 4 * se
            ok2 &= good
            say(f"    {name:30s} err(truth)={et:.4f} err(twin)={ew:.4f} max={max(et, ew):.4f} "
                f">= {bound:.4f} - 4SE ({4 * se:.4f}) {'ok' if good else 'FAIL'}")
    say('L2', 'PASS' if ok2 else 'FAIL')
    ok_all &= ok2

    # ---------------- L3 ----------------
    say('\n## L3 Proposition 11 (pointwise zone rule, beta = 0.05)')
    ok3 = True
    p3 = [p for p in l2pts if p['ray'] == 'prey axis' and abs(p['target'] - 0.30) < 1e-12]
    if not p3:
        ok3 = False
        say('  L3 point missing')
    else:
        pt = p3[0]
        a = law_row(pt['u'], E)[0]
        K = pt['K']
        d = SIGMA ** 2 * (D.Minv @ a) / K
        xi0 = xi_x - pt['mu'] * d
        w = D.w(a)
        for r in L3_RATIOS:
            m = r * np.sqrt(K)
            xi = xi0 + m * d
            mhat = a @ xi + SIGMA * (rng.standard_normal((R_LIN, N)) @ w)
            fh = np.mean(mhat >= ZB * np.sqrt(K))
            fb = np.mean(mhat <= -ZB * np.sqrt(K))
            fa = 1 - fh - fb
            se = lambda p_: np.sqrt(max(p_ * (1 - p_), 1e-12) / R_LIN)  # noqa: E731
            ub_h = BETA + 2 * norm.cdf(r / 2) - 1
            lb_a = 2 * norm.cdf(-r / 2) - 2 * BETA
            good = fb <= BETA + 4 * se(BETA)
            good &= (ub_h >= 1) or (fh <= ub_h + 4 * se(min(ub_h, 1)))
            good &= (lb_a <= 0) or (fa >= lb_a - 4 * se(lb_a))
            eq = ''
            if r == 0.0:
                g2 = abs(fh - BETA) <= 4 * se(BETA)
                good &= g2
                eq = f' equality at m=0: |{fh:.4f}-{BETA}| {"ok" if g2 else "FAIL"}'
            if abs(r - 2 * ZB) < 1e-12:
                g2 = abs(fh - (1 - BETA)) <= 4 * se(BETA)
                good &= g2
                eq = f' equality at m=2 z_b sqrtK: |{fh:.4f}-{1 - BETA}| {"ok" if g2 else "FAIL"}'
            ok3 &= good
            say(f"  m/sqrtK={r:5.3f} holds={fh:.4f} (formula {norm.cdf(r - ZB):.4f}, bound {min(ub_h, 1):.4f}) "
                f"broken={fb:.4f} abstain={fa:.4f} (bound {max(lb_a, 0):.4f}) {'ok' if good else 'FAIL'}{eq}")
    say('L3', 'PASS' if ok3 else 'FAIL')
    ok_all &= ok3

    # ---------------- D1 ----------------
    say('\n## D1 demonstration: bagged STLSQ (ensemble SINDy) on the pair')
    d1 = []
    pred_all = True
    for rname, e in RAYS.items():
        for pt in select_points(D, xi_x, c, e, D1_BOUNDS, 'bound'):
            if pt is None:
                pred_all = False
                say('  target not attained on', rname)
                continue
            a = law_row(pt['u'], E)[0]
            K = pt['K']
            d = SIGMA ** 2 * (D.Minv @ a) / K
            pair = {'truth': xi_x, 'twin': xi_x - 2 * pt['mu'] * d}
            bound = norm.cdf(-pt['mu'] / np.sqrt(K))
            row = dict(ray=rname, t=pt['t'], u=pt['u'].tolist(), bound=bound)
            for k, v in pair.items():
                Y = (D.Th @ v)[None, :] + SIGMA * rng.standard_normal((R_STL, N))
                agree_holds, verdict_holds = [], []
                for y in Y:
                    mm = bag_margins(D.Th, y, a, rng)
                    agree_holds.append(np.mean(mm >= 0))
                    verdict_holds.append(np.median(mm) >= 0)
                agree_holds = np.array(agree_holds)
                verdict_holds = np.array(verdict_holds)
                agree_own = np.where(verdict_holds, agree_holds, 1 - agree_holds)
                err = np.mean(~verdict_holds) if k == 'truth' else np.mean(verdict_holds)
                row[k] = dict(error=float(err), median_agreement_with_own_verdict=float(np.median(agree_own)),
                              median_share_saying_holds=float(np.median(agree_holds)))
            pred = (row['twin']['median_agreement_with_own_verdict'] >= 0.9) and (row['twin']['error'] >= 0.5)
            row['prediction_held'] = bool(pred)
            pred_all &= pred
            d1.append(row)
            say(f"  {rname:13s} t={pt['t']:.3f} u=({pt['u'][0]:.3f},{pt['u'][1]:.3f}) minimax error {bound:.3f} | "
                f"truth: error {row['truth']['error']:.3f}, agreement {row['truth']['median_agreement_with_own_verdict']:.3f} | "
                f"twin: error {row['twin']['error']:.3f}, agreement {row['twin']['median_agreement_with_own_verdict']:.3f} "
                f"| prediction {'held' if pred else 'did not hold'}")
    say('D1 prediction (twin: median agreement >= 0.9 and error >= 0.5 at all six points):',
        'HELD' if pred_all else 'DID NOT HOLD')
    record['D1'] = d1

    say('\nALL_OK', bool(ok_all), f'(L1-L3; D1 is a demonstration)  runtime {time.time() - t0:.0f} s')
    with open(out_file, 'w') as fh:
        fh.write('\n'.join(OUT) + '\n')
    with open(os.path.splitext(out_file)[0] + '_D1.json', 'w') as fh:
        json.dump(record, fh, indent=1)


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', 'results', 'check_law_limit.txt')
    main(out)
