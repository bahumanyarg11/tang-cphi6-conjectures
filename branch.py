from etalib import *
import numpy as np, sys
N = 2400
t  = eta_quotient({12: 4, 2: 2, 6: -2, 4: -4}, N)
y  = eta_quotient({4: 3, 3: 1, 12: -1, 1: -3}, N)
p0 = eta_quotient({12: 4, 3: 12, 2: 8, 6: -8, 4: -12, 1: -4}, N)
p1 = eta_quotient({12: 2, 3: 6, 2: 4, 6: -4, 4: -6, 1: -2}, N)
A  = eta_quotient({9: 9, 4: 2, 2: 5, 36: -2, 18: -5, 1: -9}, N)
Ap = eta_quotient({9: 8, 4: 2, 2: 5, 36: -2, 18: -6, 1: -9, 3: 3, 6: -1}, N)

def t_series(F, K):
    """formal expansion F = sum_{k>=ord} c_k t^k, K terms (exact)."""
    res = {F.order + i: int(c) for i, c in enumerate(F.poly.coeffs()) if c}
    hi = F.order + F.prec
    out = {}
    k = F.order
    while k < F.order + K:
        cval = res.get(k, 0)
        if cval:
            out[k] = cval
            for e, v in t_series_pow(t, k, hi).items():
                res[e] = res.get(e, 0) - cval * v
                if res[e] == 0: del res[e]
        k += 1
    return out

def div(F, G):
    """F/G for QS with G having +-1 leading coeff."""
    inv = inv_series(G.poly, min(F.prec, G.prec))
    return QS(F.order - G.order, fmpz_poly(F.poly.coeffs()[:min(F.prec,G.prec)]) * inv, min(F.prec, G.prec))

def as_rational_in_t(F, K=120):
    """Try F = P(t)/(1-3t)^e : multiply t-series by (1-3t)^e and look for termination."""
    ser = t_series(F, K)
    ks = sorted(ser); lo = ks[0]
    arr = [ser.get(lo + i, 0) for i in range(K)]
    for e in range(0, 60):
        # multiply by (1-3t)^e
        b = arr[:]
        for _ in range(e):
            b = [b[i] - 3 * (b[i - 1] if i else 0) for i in range(len(b))]
        nz = [i for i, v in enumerate(b) if v]
        if nz and nz[-1] < K - 30:
            return e, lo, b[:nz[-1] + 1]
    return None

def v3(x):
    if x == 0: return 99
    v = 0
    while x % 3 == 0: x //= 3; v += 1
    return v

if __name__ == "__main__":
    for m in range(0, 3):
        for k in range(-1, 3):
            f = p1
            for _ in range(m): f = f * y
            for _ in range(abs(k)):
                f = f * t if k > 0 else div(f, t)
            F = U3(Ap * f)
            for name, P in (("p0", p0), ("p1", p1)):
                r = as_rational_in_t(div(F, P))
                if r:
                    e, lo, poly = r
                    vals = [(lo + i, v3(c)) for i, c in enumerate(poly) if c]
                    print(f"U_A'(p1 y^{m} t^{k}) = {name} * y^{e} * sum_n a_n t^n,  n from {lo}..{lo+len(poly)-1};  (n, v3(a_n)) = {vals}")
                    break
            else:
                print(f"m={m} k={k}: no p0/p1 * y^e * poly form found")
