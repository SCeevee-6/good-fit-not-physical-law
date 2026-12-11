"""Vectorised interval arithmetic on sympy expressions, and a branch-and-bound sign prover (protocol AU).

Used only on the TRUE formulas, to decide which laws they obey on a box (law mining) and whether they are
finite there. Every operation is rounded outward by a relative 4e-15 plus an absolute 1e-300, which covers
the float error of numpy's elementary functions. An interval that may contain a pole or leave a function's
domain comes back as NaN, and the prover then splits or gives up; it never claims a sign it has not shown.
"""
import numpy as np
import sympy as sp

EPS_R, EPS_A = 4e-15, 1e-300
PI = np.pi


def _out(lo, hi):
    return lo - np.abs(lo) * EPS_R - EPS_A, hi + np.abs(hi) * EPS_R + EPS_A


def _bad(lo, hi, mask):
    lo = np.where(mask, np.nan, lo)
    hi = np.where(mask, np.nan, hi)
    return lo, hi


def _mul(a, b):
    p = np.stack([a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]])
    with np.errstate(invalid='ignore'):
        return _out(np.min(p, 0), np.max(p, 0))


def _recip(a):
    lo, hi = a
    z = (lo <= 0) & (hi >= 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        r = _out(1.0 / hi, 1.0 / lo)
    return _bad(r[0], r[1], z)


def _powi(a, n):
    lo, hi = a
    if n == 0:
        return np.ones_like(lo), np.ones_like(hi)
    if n < 0:
        return _recip(_powi(a, -n))
    with np.errstate(over='ignore', invalid='ignore'):
        if n % 2 == 1:
            return _out(lo ** n, hi ** n)
        l2, h2 = lo ** n, hi ** n
        nlo = np.where((lo <= 0) & (hi >= 0), 0.0, np.minimum(l2, h2))
        return _out(nlo, np.maximum(l2, h2))


def _powr(a, r):
    lo, hi = a
    tiny = (lo < 0) & (lo >= -1e-12 * (1 + np.abs(hi)))     # below 0 only through outward rounding
    lo = np.where(tiny, 0.0, lo)
    neg = lo < 0
    with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
        if r > 0:
            out = _out(np.maximum(lo, 0) ** r, np.maximum(hi, 0) ** r)
        else:
            z = lo <= 0
            out = _out(hi ** r, lo ** r)
            out = _bad(out[0], out[1], z)
    return _bad(out[0], out[1], neg)


def _sin(a):
    lo, hi = a
    with np.errstate(invalid='ignore'):
        slo, shi = np.sin(lo), np.sin(hi)
        nlo, nhi = np.minimum(slo, shi), np.maximum(slo, shi)
        # a maximum at pi/2 + 2 k pi inside [lo, hi]?
        kmax = np.ceil((lo - PI / 2) / (2 * PI))
        has_max = PI / 2 + 2 * PI * kmax <= hi
        kmin = np.ceil((lo + PI / 2) / (2 * PI))
        has_min = -PI / 2 + 2 * PI * kmin <= hi
        nhi = np.where(has_max, 1.0, nhi)
        nlo = np.where(has_min, -1.0, nlo)
        wide = (hi - lo) >= 2 * PI
        nlo = np.where(wide, -1.0, nlo)
        nhi = np.where(wide, 1.0, nhi)
    lo2, hi2 = _out(nlo, nhi)
    return np.maximum(lo2, -1.0), np.minimum(hi2, 1.0)


def _cos(a):
    return _sin((a[0] + PI / 2, a[1] + PI / 2))


def _tan(a):
    lo, hi = a
    # pole at pi/2 + k pi inside?
    k = np.ceil((lo - PI / 2) / PI)
    pole = PI / 2 + k * PI <= hi
    with np.errstate(invalid='ignore'):
        r = _out(np.tan(lo), np.tan(hi))
    return _bad(r[0], r[1], pole | ((hi - lo) >= PI))


def _mono(f):
    def g(a):
        with np.errstate(invalid='ignore', over='ignore', divide='ignore'):
            return _out(f(a[0]), f(a[1]))
    return g


def _log(a):
    lo, hi = a
    with np.errstate(invalid='ignore', divide='ignore'):
        r = _out(np.log(lo), np.log(hi))
    return _bad(r[0], r[1], lo <= 0)


def _abs(a):
    lo, hi = a
    nlo = np.where(lo >= 0, lo, np.where(hi <= 0, -hi, 0.0))
    nhi = np.maximum(np.abs(lo), np.abs(hi))
    return nlo, nhi


def _asin(a):
    lo, hi = a
    with np.errstate(invalid='ignore'):
        r = _out(np.arcsin(lo), np.arcsin(hi))
    return _bad(r[0], r[1], (lo < -1) | (hi > 1))


def _acos(a):
    lo, hi = a
    with np.errstate(invalid='ignore'):
        r = _out(np.arccos(hi), np.arccos(lo))
    return _bad(r[0], r[1], (lo < -1) | (hi > 1))


def _cosh(a):
    lo, hi = a
    with np.errstate(over='ignore'):
        c1, c2 = np.cosh(lo), np.cosh(hi)
    nlo = np.where((lo <= 0) & (hi >= 0), 1.0, np.minimum(c1, c2))
    return _out(nlo, np.maximum(c1, c2))


UNARY = {sp.sin: _sin, sp.cos: _cos, sp.tan: _tan, sp.exp: _mono(np.exp), sp.log: _log, sp.Abs: _abs,
         sp.tanh: _mono(np.tanh), sp.sinh: _mono(np.sinh), sp.cosh: _cosh, sp.atan: _mono(np.arctan),
         sp.asin: _asin, sp.acos: _acos}


def ieval(e, env):
    """Interval of sympy expression e over boxes. env: {Symbol: (lo array, hi array)}."""
    if e.is_Symbol:
        return env[e]
    if e.is_Number or e.is_NumberSymbol:
        v = float(e)
        n = len(next(iter(env.values()))[0])
        lo, hi = _out(np.full(n, v), np.full(n, v))
        return lo, hi
    if isinstance(e, sp.Add):
        lo, hi = ieval(e.args[0], env)
        for a in e.args[1:]:
            l2, h2 = ieval(a, env)
            lo, hi = _out(lo + l2, hi + h2)
        return lo, hi
    if isinstance(e, sp.Mul):
        r = ieval(e.args[0], env)
        for a in e.args[1:]:
            r = _mul(r, ieval(a, env))
        return r
    if isinstance(e, sp.Pow):
        base, ex = e.args
        b = ieval(base, env)
        if ex.is_Integer:
            return _powi(b, int(ex))
        if ex.is_number:
            return _powr(b, float(ex))
        # x ** y with symbolic exponent: exp(y log x)
        return ieval(sp.exp(ex * sp.log(base)), env)
    if isinstance(e, sp.cot):
        return _recip(_tan(ieval(e.args[0], env)))
    if isinstance(e, (sp.Max, sp.Min)):
        rs = [ieval(a, env) for a in e.args]
        f = np.maximum if isinstance(e, sp.Max) else np.minimum
        lo, hi = rs[0]
        for l2, h2 in rs[1:]:
            lo, hi = f(lo, l2), f(hi, h2)
        return lo, hi
    for cls, fn in UNARY.items():
        if isinstance(e, cls):
            return fn(ieval(e.args[0], env))
    raise NotImplementedError(type(e).__name__)


def prove_sign(e, syms, box, sign, max_boxes=40000, batch=1024, fpoint=None):
    """Return 'proved' if sign * e > 0 on the whole box, 'false' if a point with sign * e <= 0 (or a point where
    e is not finite) was found, else 'unresolved'. box: list of (lo, hi). fpoint: numpy function for point
    checks (optional)."""
    m = len(syms)
    q = [np.array([[b[0] for b in box]]), np.array([[b[1] for b in box]])]
    los, his = q
    done = 0
    while len(los):
        L, H = los[:batch], his[:batch]
        los, his = los[batch:], his[batch:]
        done += len(L)
        env = {s: (L[:, i], H[:, i]) for i, s in enumerate(syms)}
        lo, hi = ieval(e, env)
        if sign < 0:
            lo, hi = -hi, -lo
        ok = np.isfinite(lo) & (lo > 0)
        undecided = ~ok
        if fpoint is not None and undecided.any():
            ctr = 0.5 * (L[undecided] + H[undecided])
            with np.errstate(all='ignore'):
                v = sign * np.asarray(fpoint(*[ctr[:, i] for i in range(m)]), dtype=float) * np.ones(len(ctr))
            if np.any(~np.isfinite(v)) or np.any(v <= 0):
                return 'false'
        if not undecided.any():
            continue
        if done > max_boxes:
            return 'unresolved'
        L, H = L[undecided], H[undecided]
        w = H - L
        k = np.argmax(w / np.maximum(np.abs(L) + np.abs(H), 1e-12), axis=1)
        mid = 0.5 * (L[np.arange(len(L)), k] + H[np.arange(len(L)), k])
        L2, H2 = L.copy(), H.copy()
        H[np.arange(len(L)), k] = mid
        L2[np.arange(len(L)), k] = mid
        los = np.concatenate([los, L, L2]) if len(los) else np.concatenate([L, L2])
        his = np.concatenate([his, H, H2]) if len(his) else np.concatenate([H, H2])
    return 'proved'


def prove_finite(e, syms, box, max_boxes=40000, batch=1024):
    """'proved' if the interval enclosure of e is finite on a cover of the box, else 'unresolved'."""
    los, his = np.array([[b[0] for b in box]]), np.array([[b[1] for b in box]])
    done = 0
    while len(los):
        L, H = los[:batch], his[:batch]
        los, his = los[batch:], his[batch:]
        done += len(L)
        env = {s: (L[:, i], H[:, i]) for i, s in enumerate(syms)}
        lo, hi = ieval(e, env)
        bad = ~(np.isfinite(lo) & np.isfinite(hi))
        if not bad.any():
            continue
        if done > max_boxes:
            return 'unresolved'
        L, H = L[bad], H[bad]
        if np.max(H - L) < 1e-9:
            return 'unresolved'
        w = H - L
        k = np.argmax(w / np.maximum(np.abs(L) + np.abs(H), 1e-12), axis=1)
        idx = np.arange(len(L))
        mid = 0.5 * (L[idx, k] + H[idx, k])
        L2, H2 = L.copy(), H.copy()
        H[idx, k] = mid
        L2[idx, k] = mid
        los = np.concatenate([los, L, L2]) if len(los) else np.concatenate([L, L2])
        his = np.concatenate([his, H, H2]) if len(his) else np.concatenate([H, H2])
    return 'proved'
