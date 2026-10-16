import numpy as np
from etalib import *
from etalib import _trunc
from branch import t_series, div, y, p1
K = 14; M = 3 ** K
c = np.load("cphi6_mod3^14_N4000000.npy")
T = 30
def red(P): return QS(P.order, fmpz_poly([int(x) % M for x in P.poly.coeffs()[:T]]), T)
def mulmod(P, Q): return QS(P.order + Q.order, fmpz_poly([int(x) % M for x in _trunc(P.poly * Q.poly, T).coeffs()]), T)
def ypow(m):
    ym = QS(0, fmpz_poly([1]), T); base = red(QS(0, y.poly, T)); e = m
    while e:
        if e & 1: ym = mulmod(ym, base)
        base = mulmod(base, base); e >>= 1
    return ym
prod = fmpz_poly([1])
for d, r in {1: 9, 3: 1, 2: -5, 4: -2, 6: -2}.items():
    prod = _trunc(prod * eta_power(d, r, T + 2), T + 2)
ge = lambda n: 2 if n == 0 else (2 * n + 5) // 3
for a in range(1, 6):
    lam = (3 ** (2 * a + 1) + 1) // 4
    F = [int(c[3 ** (2 * a) * n + lam]) % M for n in range(T)]
    L = QS(0, _trunc(prod * fmpz_poly(F), T), T)
    Qs = red(div(L, mulmod(red(QS(0, p1.poly, T)), ypow(3 ** (2 * a + 1) - 3))))
    ser = t_series(Qs, 8)
    e = [((ser.get(n, 0) % M) // 3 ** (a + ge(n))) % 243 for n in range(6)]
    print(f"alpha={a}: e[0..5] from raw cphi6 data = {tuple(e)}")
# direct data checks of (1.25), (1.26)
def ok(lhs_m, lhs_r, rhs_m, rhs_r, mod, mult=3):
    nmax = (len(c) - lhs_r) // lhs_m
    return all((int(c[lhs_m * n + lhs_r]) - mult * int(c[rhs_m * n + rhs_r])) % mod == 0 for n in range(min(nmax, 20000)))
for a in range(1, 5):
    r125 = ok(3 ** (2 * a + 2), (3 ** (2 * a + 3) + 1) // 4, 3 ** (2 * a), (3 ** (2 * a + 1) + 1) // 4, 3 ** (a + 4))
    r126 = ok(3 ** (2 * a + 3), (7 * 3 ** (2 * a + 2) + 1) // 4, 3 ** (2 * a + 1), (7 * 3 ** (2 * a) + 1) // 4, 3 ** (a + 6)) if a <= 3 else None
    print(f"data check alpha={a}: (1.25) {r125}   (1.26) {r126}")
