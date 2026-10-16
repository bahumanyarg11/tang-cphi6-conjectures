from etalib import *
import numpy as np
N = 1500
t  = eta_quotient({12: 4, 2: 2, 6: -2, 4: -4}, N)
y  = eta_quotient({4: 3, 3: 1, 12: -1, 1: -3}, N)
p0 = eta_quotient({12: 4, 3: 12, 2: 8, 6: -8, 4: -12, 1: -4}, N)
p1 = eta_quotient({12: 2, 3: 6, 2: 4, 6: -4, 4: -6, 1: -2}, N)
A  = eta_quotient({9: 9, 4: 2, 2: 5, 36: -2, 18: -5, 1: -9}, N)
B  = eta_quotient({9: 1, 2: 2, 18: -2, 1: -1}, N)

def laurent_in_t(coeffs, N):
    """sum c_k t^k as QS"""
    acc = {}
    for k, c in coeffs.items():
        for e, v in t_series_pow(t, k, N).items():
            acc[e] = acc.get(e, 0) + c * v
    o = min(e for e, v in acc.items() if v)
    return QS(o, fmpz_poly([acc.get(o + i, 0) for i in range(N - o)]), N - o)

# L0 from generating function: check  L0 = q^{-1} * prod(...) * sum cphi6(n) q^n
c = np.load("cphi6_mod3^14_N4000000.npy")  # mod 3^14 (fine for small checks)
L0 = laurent_in_t({-1: 1, 0: 27, 1: 3, 2: 9}, N)
P = eta_quotient({1: 9, 3: 1, 2: -5, 4: -2, 6: -2, 24: 0}, N) if False else None
# prod (1-q^n)^9 (1-q^3n) / ((1-q^2n)^5 (1-q^4n)^2 (1-q^6n)^2)  (pure product, no q-power)
from etalib import eta_power, _trunc
prod = fmpz_poly([1])
for d, r in {1: 9, 3: 1, 2: -5, 4: -2, 6: -2}.items():
    prod = _trunc(prod * eta_power(d, r, N), N)
G = QS(-1, _trunc(prod * fmpz_poly([int(x) for x in c[:N]]), N), N)
M = 3 ** 14
ok = all((G.coeff(e) - L0.coeff(e)) % M == 0 for e in range(-1, 400))
print("L0 = t^-1+27+3t+9t^2 matches q^-1*prod*sum cphi6(n)q^n (mod 3^14, 400 coeffs):", ok)

# L1 = U_A(L0) and Chen-Yin's closed form
L1 = U3(A * L0)
pref = p0
for _ in range(8):
    pref = pref * y
target = {-1: 4 * 9, 0: 71 * 81, 1: 2351 * 27, 2: 89 * 243, 3: -1975 * 81, 4: 407 * 243, 5: -19 * 3 ** 7, 6: 11 * 3 ** 7, 7: -3 ** 8}
rhs = pref * laurent_in_t(target, N)
ok1 = all(L1.coeff(e) == rhs.coeff(e) for e in range(L1.order, L1.order + L1.prec - 5) if rhs.coeff(e) is not None)
print("Chen-Yin (3.2) L1 = U_A(L0) reproduced exactly:", ok1, " (compared", L1.prec - 5, "coefficients)")
