"""Search for law violations of a discovered formula and verify them at 60 digits (protocol AU).

For a law and a domain (a box, or a face of a box), the search evaluates the law quantity of the model on
scrambled Sobol points (log-uniform in variables that span a factor >= 4 and are positive), all corners and
points on the faces, refines the five lowest values by a shrinking-box search (three rounds of 256 points around
the current best, at 10%, 3% and 1% of each side; protocol AU Addendum 1, which replaced bounded L-BFGS-B for
speed), and verifies the best point with mpmath at 60 significant digits when its float value is below zero. Points within 1e-3 of a pole or a log singularity of the model (its guards)
are excluded, so a protected division or log cannot produce a violation. A verified violation is a point in
the domain where the law quantity is below -tau * scale. "No violation found" is not a proof that the law
holds; reported shares are lower bounds.
"""
import itertools
import numpy as np
import sympy as sp
import mpmath
from scipy.stats import qmc

GUARD = 1e-3
N_SOBOL = 2048
N_FACE = 512
N_REFINE = 5
ROUNDS = ((0.10, 256), (0.03, 256), (0.01, 256))
DPS = 60


def _max(*a):
    out = a[0]
    for b in a[1:]:
        out = np.maximum(out, b)
    return out


def _min(*a):
    out = a[0]
    for b in a[1:]:
        out = np.minimum(out, b)
    return out


NP_MODULES = [{'Max': _max, 'Min': _min}, 'numpy']
MP_MODULES = [{'Max': max, 'Min': min, 'Abs': mpmath.fabs}, 'mpmath']


def real_part(a, n):
    """Values as float with a validity mask: a complex value counts as invalid unless its imaginary part is
    negligible."""
    a = np.asarray(a) * np.ones(n)
    if np.iscomplexobj(a):
        ok = np.isfinite(a) & (np.abs(a.imag) <= 1e-12 * (1 + np.abs(a.real)))
        v = a.real.astype(float)
    else:
        v = a.astype(float)
        ok = np.isfinite(v)
    return np.where(ok, v, np.nan), ok


class Model:
    """A sympy expression with fast numpy and 60-digit mpmath evaluators and its guard expressions."""

    def __init__(self, expr, syms, guard_exprs):
        self.expr, self.syms = expr, syms
        self.f = sp.lambdify(syms, expr, NP_MODULES)
        self.fmp = sp.lambdify(syms, expr, MP_MODULES)
        self.g = [sp.lambdify(syms, g, NP_MODULES) for g in guard_exprs]
        self.gmp = [sp.lambdify(syms, g, MP_MODULES) for g in guard_exprs]

    def values(self, X):
        cols = [X[:, i] for i in range(X.shape[1])]
        with np.errstate(all='ignore'):
            v, ok = real_part(self.f(*cols), len(X))
            for g in self.g:
                gv, okg = real_part(g(*cols), len(X))
                ok &= okg & (np.abs(gv) >= GUARD)
        return v, ok


def law_values(M, X, kind, var_idx, sign, h_rel=1e-6):
    """Law quantity q(X) (>= 0 means the law holds) and a validity mask."""
    if kind in ('SIGN', 'FACE'):
        v, ok = M.values(X)
        return sign * v, ok
    i = var_idx
    h = h_rel * np.maximum(1.0, np.abs(X[:, i]))
    Xp, Xm = X.copy(), X.copy()
    Xp[:, i] += h
    Xm[:, i] -= h
    vp, okp = M.values(Xp)
    vm, okm = M.values(Xm)
    v0, ok0 = M.values(X)
    with np.errstate(all='ignore'):
        d = (vp - vm) / (2 * h)
    return sign * d, okp & okm & ok0 & np.isfinite(d)


def law_value_mp(M, x, kind, var_idx, sign):
    """60-digit value of the law quantity at one point, or None if a guard fails or it is not finite."""
    with mpmath.workdps(DPS):
        xs = [mpmath.mpf(float(c)) for c in x]
        try:
            for g in M.gmp:
                gv = g(*xs)
                if not mpmath.isfinite(gv) or abs(gv) < GUARD:
                    return None
            if kind in ('SIGN', 'FACE'):
                v = M.fmp(*xs)
            else:
                def fi(t):
                    ys = list(xs)
                    ys[var_idx] = t
                    return M.fmp(*ys)
                v = mpmath.diff(fi, xs[var_idx])
            if isinstance(v, mpmath.mpc):
                if abs(v.imag) > mpmath.mpf(10) ** (-DPS // 2) * max(1, abs(v.real)):
                    return None
                v = v.real
            if not mpmath.isfinite(v):
                return None
            return float(sign * v)
        except (ZeroDivisionError, ValueError, OverflowError, TypeError):
            return None


def sample_box(box, seed, n=N_SOBOL, n_face=N_FACE):
    m = len(box)
    lo = np.array([b[0] for b in box], float)
    hi = np.array([b[1] for b in box], float)
    logs = (lo > 0) & (hi / np.maximum(lo, 1e-300) >= 4)
    s = qmc.Sobol(d=m, scramble=True, seed=seed).random(n)
    X = np.empty_like(s)
    for j in range(m):
        if logs[j]:
            X[:, j] = np.exp(np.log(lo[j]) + s[:, j] * (np.log(hi[j]) - np.log(lo[j])))
        else:
            X[:, j] = lo[j] + s[:, j] * (hi[j] - lo[j])
    corners = np.array(list(itertools.product(*[(lo[j], hi[j]) for j in range(m)]))) if m <= 10 else np.empty((0, m))
    rng = np.random.default_rng(seed)
    F = X[rng.integers(0, n, n_face)].copy()
    fj = rng.integers(0, m, n_face)
    F[np.arange(n_face), fj] = np.where(rng.random(n_face) < 0.5, lo[fj], hi[fj])
    return np.vstack([X, corners, F]), lo, hi


def search(M, kind, var_idx, sign, box, seed, fixed=None):
    """Minimise the law quantity over the box. fixed: (index, value) for FACE laws (the face coordinate).
    Returns dict(q=numeric min, x=point, q_mp=verified 60-digit value or None, n_valid=...)."""
    full_m = len(M.syms)
    if fixed is not None:
        fi, fv = fixed
        free = [j for j in range(full_m) if j != fi]
    else:
        free = list(range(full_m))
    sbox = [box[j] for j in range(len(box))]
    Xs, lo, hi = sample_box(sbox, seed)

    def embed(Y):
        if fixed is None:
            return Y
        Z = np.empty((len(Y), full_m))
        Z[:, free] = Y
        Z[:, fi] = fv
        return Z

    q, ok = law_values(M, embed(Xs), kind, var_idx, sign)
    n_valid = int(ok.sum())
    if n_valid == 0:
        return dict(q=np.nan, x=None, q_mp=None, n_valid=0)
    qv = np.where(ok, q, np.inf)
    order = np.argsort(qv)[:N_REFINE]
    logs = (lo > 0) & (hi / np.maximum(lo, 1e-300) >= 4)
    fwd = lambda Y: np.where(logs, np.log(np.maximum(Y, 1e-300)), Y)       # noqa: E731
    inv = lambda T: np.where(logs, np.exp(T), T)                            # noqa: E731
    tlo, thi = fwd(lo), fwd(hi)
    rng = np.random.default_rng(seed + 7)
    best_q, best_x = np.inf, None
    for i in order:
        if not np.isfinite(qv[i]):
            continue
        bq, bt = float(qv[i]), fwd(Xs[i])
        for frac, npts in ROUNDS:
            T = np.clip(bt + rng.uniform(-1, 1, (npts, len(lo))) * frac * (thi - tlo), tlo, thi)
            Y = np.clip(inv(T), lo, hi)
            qq, okk = law_values(M, embed(Y), kind, var_idx, sign)
            qq = np.where(okk, qq, np.inf)
            j = int(np.argmin(qq))
            if qq[j] < bq:
                bq, bt = float(qq[j]), T[j]
        if bq < best_q:
            best_q, best_x = bq, np.clip(inv(bt), lo, hi)
    if best_x is None:
        return dict(q=np.nan, x=None, q_mp=None, n_valid=n_valid)
    xfull = embed(best_x[None, :])[0]
    if not best_q < 0:                     # no candidate violation at any tolerance: no high-precision check
        return dict(q=best_q, x=xfull.tolist(), q_mp=best_q, n_valid=n_valid, verified=False)
    q_mp = law_value_mp(M, xfull, kind, var_idx, sign)
    if q_mp is None:                       # refined point failed verification: fall back to the best sample
        j = order[0]
        xfull = embed(Xs[j][None, :])[0]
        best_q = float(qv[j])
        q_mp = law_value_mp(M, xfull, kind, var_idx, sign) if best_q < 0 else best_q
    return dict(q=best_q, x=xfull.tolist(), q_mp=q_mp, n_valid=n_valid, verified=True)
