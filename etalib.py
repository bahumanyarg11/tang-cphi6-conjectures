"""Exact q-series of eta quotients, U_3, and t-expansion (Chen–Yin conventions, level 12/36)."""
from flint import fmpz_poly, fmpq_poly, fmpz
from fractions import Fraction

PREC = 1200


def euler_poly(d, N):
    """prod_{n>=1}(1-q^{dn}) truncated at q^N."""
    c = [0] * N
    k = 0
    while True:
        hit = False
        for kk in ([0] if k == 0 else [k, -k]):
            e = d * (kk * (3 * kk - 1) // 2)
            if e < N:
                c[e] += -1 if kk % 2 else 1
                hit = True
        if not hit and k > 0:
            break
        k += 1
    return fmpz_poly(c)


class QS:
    """q^order * poly  (poly has nonzero constant term or is zero), exact integer coefficients."""
    def __init__(self, order, poly, prec=PREC):
        self.order, self.poly, self.prec = order, poly, prec

    def __mul__(self, o):
        if isinstance(o, int):
            return QS(self.order, self.poly * o, self.prec)
        p = min(self.prec, o.prec)
        return QS(self.order + o.order, (self.poly * o.poly).truncate(p) if hasattr(fmpz_poly, 'truncate') else _trunc(self.poly * o.poly, p), p)
    __rmul__ = __mul__

    def coeff(self, e):
        k = e - self.order
        return int(self.poly[k]) if 0 <= k < self.prec else (0 if k < 0 else None)


def _trunc(p, n):
    cs = p.coeffs()[:n]
    return fmpz_poly(cs)


def inv_series(p, N):
    """1/p for p with constant term +-1, truncated at N."""
    c = [int(x) for x in p.coeffs()] + [0] * N
    c0 = c[0]
    assert c0 in (1, -1)
    out = [0] * N
    out[0] = c0
    for n in range(1, N):
        s = 0
        for k in range(1, n + 1):
            if c[k]:
                s += c[k] * out[n - k]
        out[n] = -s * c0
    return fmpz_poly(out)


_EPOW = {}


def eta_power(d, r, N):
    key = (d, r, N)
    if key not in _EPOW:
        base = euler_poly(d, N)
        if r < 0:
            base = inv_series(base, N)
            r = -r
        acc = fmpz_poly([1])
        for _ in range(r):
            acc = _trunc(acc * base, N)
        _EPOW[key] = acc
    return _EPOW[key]


def eta_quotient(rs, N=PREC):
    """rs: dict delta -> exponent.  Returns QS with exact order sum(delta*r)/24 (must be integer)."""
    num = sum(d * r for d, r in rs.items())
    assert num % 24 == 0, f"non-integral q-order {num}/24"
    acc = fmpz_poly([1])
    for d, r in rs.items():
        if r:
            acc = _trunc(acc * eta_power(d, r, N), N)
    return QS(num // 24, acc, N)


def U3(f):
    """U_3 on q^order * poly."""
    cs = f.poly.coeffs()
    out = {}
    lo = None
    for k, c in enumerate(cs):
        e = f.order + k
        if e % 3 == 0 and c != 0:
            out[e // 3] = int(c)
    if not out:
        return QS(0, fmpz_poly([0]), f.prec // 3)
    o = min(out)
    hi = (f.order + f.prec - 1) // 3
    return QS(o, fmpz_poly([out.get(o + i, 0) for i in range(hi - o + 1)]), hi - o + 1)


def t_expand(F, kmin, kmax, t):
    """Write F (QS) as sum_{k=kmin}^{kmax} c_k t^k; returns dict and residual order (verification)."""
    # work with exact rational coefficient arrays
    res = {F.order + i: int(c) for i, c in enumerate(F.poly.coeffs()) if c != 0}
    prec_hi = F.order + F.prec
    tp = {}
    coeffs = {}
    # precompute t^k series as dicts
    def tpow(k):
        if k not in tp:
            S = t_series_pow(t, k, prec_hi)
            tp[k] = S
        return tp[k]
    for k in range(kmin, kmax + 1):
        c = res.get(k, 0)
        if c:
            S = tpow(k)
            coeffs[k] = c
            for e, v in S.items():
                if e < prec_hi:
                    res[e] = res.get(e, 0) - c * v
                    if res[e] == 0:
                        del res[e]
    leftover = min(res) if res else None
    return coeffs, leftover, prec_hi


_TP = {}


def t_series_pow(t, k, hi):
    """t^k as dict exponent->coeff (t = q + ..., t^{-1} via inverse)."""
    key = (k, hi)
    if key in _TP:
        return _TP[key]
    base = t.poly  # t = q * base
    if k >= 0:
        acc = fmpz_poly([1])
        for _ in range(k):
            acc = _trunc(acc * base, hi)
    else:
        inv = inv_series(base, hi + 10)
        acc = fmpz_poly([1])
        for _ in range(-k):
            acc = _trunc(acc * inv, hi + 10)
    d = {k + i: int(c) for i, c in enumerate(acc.coeffs()) if c != 0 and k + i < hi}
    _TP[key] = d
    return d
