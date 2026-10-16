"""
Exact machinery for the Chen–Yin U-sequence and the new branch operator U_{A'}.
Laurent polynomials in t are dicts {exp: int}.
"""
from etalib import *
from etalib import _trunc
from branch import t_series, div
import functools, pickle, os

N = 2600
t  = eta_quotient({12: 4, 2: 2, 6: -2, 4: -4}, N)
y  = eta_quotient({4: 3, 3: 1, 12: -1, 1: -3}, N)
p0 = eta_quotient({12: 4, 3: 12, 2: 8, 6: -8, 4: -12, 1: -4}, N)
p1 = eta_quotient({12: 2, 3: 6, 2: 4, 6: -4, 4: -6, 1: -2}, N)
OPS = {
    "A":  (eta_quotient({9: 9, 4: 2, 2: 5, 36: -2, 18: -5, 1: -9}, N), p1, p0, 8),
    "B":  (eta_quotient({9: 1, 2: 2, 18: -2, 1: -1}, N), p0, p1, 0),
    "Ap": (eta_quotient({9: 8, 4: 2, 2: 5, 36: -2, 18: -6, 1: -9, 3: 3, 6: -1}, N), p1, p1, 7),
}
# name -> (multiplier, input prefactor u, output prefactor v, a) :  U(u y^m t^k) = v y^(3m+a) P(t)

def padd(P, Q, c=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + c * v
        if R[k] == 0: del R[k]
    return R

def pmul(P, Q):
    R = {}
    for a, x in P.items():
        for b, z in Q.items():
            R[a + b] = R.get(a + b, 0) + x * z
    return {k: v for k, v in R.items() if v}

def base_relation(op, m, k):
    mult, u, v, a = OPS[op]
    f = u
    for _ in range(m): f = f * y
    for _ in range(abs(k)):
        f = f * t if k > 0 else div(f, t)
    F = U3(mult * f)
    pre = v
    for _ in range(3 * m + a): pre = pre * y
    ser = t_series(div(F, pre), 160)
    # must terminate (Laurent polynomial): check tail zeros
    ks = sorted(ser)
    assert ks[-1] < min(ser) + 120, f"no termination {op} m={m} k={k}"
    return ser

# t-recurrence: P_{j+3} = t P_j - 3t^2 P_{j+1} + (9t^3 - 6t) P_{j+2}
G_T = ({1: 1}, {2: -3}, {3: 9, 1: -6})
# y-recurrence: P_{l+3} = g0 P_l + g1 P_{l+1} + g2 P_{l+2}
G_Y = ({0: 1, 1: -18, 2: 135, 3: -540, 4: 1215, 5: -1458, 6: 729},
       {0: -3, 1: 9, 2: 81, 3: -378, 4: 243, 5: 729, 6: -729},
       {0: 3, 1: 36, 2: 27, 3: -54})

class Rel:
    def __init__(self, op):
        self.op = op
        self.cache = {}
        for m in range(3):
            for k in (-1, 0, 1):
                self.cache[(m, k)] = base_relation(op, m, k)

    def get(self, m, k):
        if (m, k) in self.cache:
            return self.cache[(m, k)]
        if m >= 3:
            g0, g1, g2 = G_Y
            R = padd(padd(pmul(g0, self.get(m - 3, k)), pmul(g1, self.get(m - 2, k))), pmul(g2, self.get(m - 1, k)))
        elif k > 1:
            a0, a1, a2 = G_T
            R = padd(padd(pmul(a0, self.get(m, k - 3)), pmul(a1, self.get(m, k - 2))), pmul(a2, self.get(m, k - 1)))
        else:  # k < -1 : solve P_j = (P_{j+3} - a1 P_{j+1} - a2 P_{j+2}) / t
            a0, a1, a2 = G_T
            S = padd(padd(self.get(m, k + 3), pmul(a1, self.get(m, k + 1)), -1), pmul(a2, self.get(m, k + 2)), -1)
            R = {e - 1: v for e, v in S.items()}
        self.cache[(m, k)] = R
        return R

if __name__ == "__main__":
    import time
    T0 = time.time()
    rels = {op: Rel(op) for op in OPS}
    print(f"27 base relations computed and verified to terminate ({time.time()-T0:.1f}s)")
    # cross-checks against direct q-series for non-base (m,k)
    ok = True
    for op in OPS:
        for (m, k) in [(3, 0), (4, 2), (2, 3), (0, -3), (5, -2)]:
            direct = base_relation(op, m, k)
            ok &= direct == rels[op].get(m, k)
    print("recurrences (t and y) reproduce direct q-series for 15 non-base relations:", ok)
    # Chen-Yin printed examples
    ua = rels["A"].get(0, 2)
    cy = {0: 11, 1: 209*3, 2: -22*27, 3: -106*27, 4: 259*81, 5: 259*81, 6: -11*3**8, 7: 68*3**7, 8: -238*3**6, 9: 7*3**8, 10: 29*3**8, 11: -16*3**9, 12: 11*3**9, 13: -3**10}
    print("Chen-Yin example U_A(p1 t^2) reproduced:", ua == cy)
    ub = rels["B"].get(3, -1)
    cy2 = {0: 37*3, 1: 2992*3, 2: 13628*9, 3: 3872*81, 4: -4814*81, 5: -7600*81, 6: 2564*243, 8: -3**10}
    print("Chen-Yin example U_B(p0 y^3 t^-1) reproduced:", ub == cy2)
    pickle.dump({op: rels[op].cache for op in OPS}, open("relations.pkl", "wb"))
