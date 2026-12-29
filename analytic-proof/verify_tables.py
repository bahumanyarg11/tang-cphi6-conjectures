"""
Recomputes every explicit number used in "A short proof of Tang's conjectures on 6-colored
generalized Frobenius partitions" from the identities (A.1)-(A.6) and Chen-Yin's polynomial P_1.

Pure Python 3 (integers only, no packages).  Running time: a few seconds.

It checks:
  (0) the identities (A.1)-(A.6), the modular equation (A.7), y = 1/(1-3t), p_0 = (1+t)^4, p_1 = (1+t)^2
      and Lemma 2.1(2), all as q-series;
  (1) Lemma 2.2: the support and valuation bounds for U_A and U_B, and a(1,0) = 66;
  (2) Corollary 3.2: y^8 P_1 lies in O_0;
  (3) Lemma 3.3: nu_3(T_jn) >= floor(n/2) - 1, for the bound G(j,n) and for the actual entries;
  (4) the coefficients of R_1 = B(y^8 P_1) quoted in Lemma 4.1;
  (5) Table 1, computed with the 10 x 10 matrix (T_jn mod 81), and the two checks used in Proposition 4.2;
  (6) Table 1 again, independently, from the generating function (1.1);
  (7) the values c phi_6(7), c phi_6(16) used in Corollary 1.3, and the congruences (1.2) on data;
  (8) Theorem 1.1 and Corollaries 1.2, 1.3 against (1.1) for alpha <= 3, including exactness at n = 0.
"""
from math import comb

# ----------------------------------------------------------------------------- q-series
N = 480                      # q-precision for the identity checks


def euler(d, n=N):
    """prod_{k>=1} (1 - q^{dk}) truncated at q^n."""
    c = [0] * n
    k = 0
    while True:
        hit = False
        for kk in ([0] if k == 0 else [k, -k]):
            e = d * (kk * (3 * kk - 1) // 2)
            if e < n:
                c[e] += -1 if kk % 2 else 1
                hit = True
        if not hit and k > 0:
            return c
        k += 1


def mul(a, b, n=N):
    c = [0] * n
    for i, x in enumerate(a[:n]):
        if x:
            for j, z in enumerate(b[:n - i]):
                if z:
                    c[i + j] += x * z
    return c


def inv(a, n=N):
    assert a[0] in (1, -1)
    b = [0] * n
    b[0] = a[0]
    for m in range(1, n):
        b[m] = -a[0] * sum(a[k] * b[m - k] for k in range(1, min(m, len(a) - 1) + 1))
    return b


def eta_q(exps, n=N):
    """(order, series) of prod f_d^{r_d}, f_d = (q^d;q^d)_inf, times q^{sum d r_d / 24}."""
    num = sum(d * r for d, r in exps.items())
    assert num % 24 == 0
    s = [1] + [0] * (n - 1)
    for d, r in exps.items():
        base = euler(d, n)
        if r < 0:
            base, r = inv(base, n), -r
        for _ in range(r):
            s = mul(s, base, n)
    return num // 24, s


class L:
    """Laurent series q^o * s."""
    def __init__(self, o, s):
        self.o, self.s = o, s

    def __mul__(self, other):
        n = min(len(self.s), len(other.s))
        return L(self.o + other.o, mul(self.s, other.s, n))

    def __add__(self, other):
        o = min(self.o, other.o)
        n = min(self.o + len(self.s), other.o + len(other.s)) - o
        a = [0] * n
        for X in (self, other):
            for i, x in enumerate(X.s):
                if 0 <= X.o + i - o < n:
                    a[X.o + i - o] += x
        return L(o, a)

    def scale(self, c):
        return L(self.o, [c * x for x in self.s])

    def coeff(self, e):
        return self.s[e - self.o] if 0 <= e - self.o < len(self.s) else 0

    def inv(self):
        return L(-self.o, inv(self.s, len(self.s)))


def eta(exps, n=N):
    return L(*eta_q(exps, n))


def U3(f):
    lo = -((-f.o) // 3)                     # ceil(o/3)
    hi = (f.o + len(f.s) - 1) // 3
    return L(lo, [f.coeff(3 * m) for m in range(lo, hi + 1)])


t = eta({12: 4, 2: 2, 6: -2, 4: -4})
y = eta({4: 3, 3: 1, 12: -1, 1: -3})
p0 = eta({12: 4, 3: 12, 2: 8, 6: -8, 4: -12, 1: -4})
p1 = eta({12: 2, 3: 6, 2: 4, 6: -4, 4: -6, 1: -2})
A = eta({9: 9, 4: 2, 2: 5, 36: -2, 18: -5, 1: -9})
B = eta({9: 1, 2: 2, 18: -2, 1: -1})


def tpow(k):
    r = L(0, [1] + [0] * (N - 1))
    base = t if k >= 0 else t.inv()
    for _ in range(abs(k)):
        r = r * base
    return r


def ypow(k):
    r = L(0, [1] + [0] * (N - 1))
    for _ in range(k):
        r = r * y
    return r


def laurent_t(P):
    acc = None
    for k, c in P.items():
        term = tpow(k).scale(c)
        acc = term if acc is None else acc + term
    return acc


# ----------------------------------------------------------------------------- Appendix A
def P(*pairs):
    return {k: c for k, c in pairs}


REL = {   # name -> {k: polynomial in t as {exponent: coefficient}}
    "A": {
        -1: P((-1, 11), (0, 38 * 27), (1, 1085 * 9), (2, 212 * 27), (3, -961 * 27), (4, 98 * 81), (5, 3**7)),
        0: P((-1, 1), (0, 95 * 3), (1, 16 * 3**5), (2, 5 * 27), (3, -308 * 27), (4, 91 * 81), (5, -20 * 3**5),
             (6, 11 * 3**5), (7, -3**6)),
        1: P((0, 22 * 3), (1, 176 * 9), (2, -11 * 81), (3, -19 * 81), (4, 8 * 81), (5, 79 * 81), (6, -88 * 3**5),
             (7, 17 * 3**7), (8, -2 * 3**9), (9, 11 * 3**7), (10, -3**8)),
    },
    "B": {
        -1: P((0, 4 * 3), (1, -14 * 3), (2, 11 * 9), (3, -81), (4, -2 * 81), (5, 5 * 81), (6, -3**5)),
        0: P((0, 5), (1, -11 * 3), (2, 2 * 81), (3, -14 * 27), (4, -27), (5, 8 * 3**5), (6, -13 * 3**5),
             (8, 5 * 3**6), (9, -3**7)),
        1: P((0, 1), (1, -9), (2, 14 * 9), (3, -28 * 27), (4, 61 * 27), (5, 23 * 81), (6, -20 * 3**6),
             (7, 8 * 3**7), (8, 25 * 3**6), (9, -23 * 3**7), (10, 2 * 3**8), (11, 5 * 3**8), (12, -3**9)),
    },
}
# U_X(u t^k) = v y^a X_k(t)
SHAPE = {"A": (A, p1, p0, 8), "B": (B, p0, p1, 0)}

print("(0) identities of Appendix A, checked as q-series:")
for name, (mult, u, v, a) in SHAPE.items():
    for k in (-1, 0, 1):
        lhs = U3(mult * u * tpow(k))
        rhs = v * ypow(a) * laurent_t(REL[name][k])
        ok = all(lhs.coeff(e) == rhs.coeff(e) for e in range(lhs.o, lhs.o + 150))
        print(f"    U_{name}( {'p1' if u is p1 else 'p0'} t^{k:+d} ):", "ok" if ok else "FAIL")
s = eta({36: 4, 6: 2, 18: -2, 12: -4})          # s(tau) = t(3 tau)
modeq = t * t * t + (s * s * s * t * t).scale(-9) + (s * t * t).scale(6) + (s * s * t).scale(3) + s.scale(-1)
print("    modular equation t^3 - (9s^3 - 6s) t^2 + 3 s^2 t - s = 0:",
      "ok" if all(modeq.coeff(e) == 0 for e in range(0, 300)) else "FAIL")
NS = 200                                          # these three checks: 200 coefficients
tt_, one_ = L(t.o, t.s[:NS]), L(0, [1] + [0] * (NS - 1))
one_t = one_ + tt_
print("    y = 1/(1-3t):", all((L(y.o, y.s[:NS]) * (one_ + tt_.scale(-3))).coeff(e) == (e == 0) for e in range(NS)),
      "   p0 = (1+t)^4:", all((one_t * one_t * one_t * one_t).coeff(e) == p0.coeff(e) for e in range(NS)),
      "   p1 = (1+t)^2:", all((one_t * one_t).coeff(e) == p1.coeff(e) for e in range(NS)))

# ----------------------------------------------------------------------------- arrays for all k
KMAX = 40


def padd(*ps):
    r = {}
    for c, p_, sh in ps:
        for e, x in p_.items():
            r[e + sh] = r.get(e + sh, 0) + c * x
    return {e: x for e, x in r.items() if x}


def extend(base):
    X = dict(base)
    for k in range(2, KMAX + 1):          # X_{k} = t X_{k-3} - 3t^2 X_{k-2} + (9t^3 - 6t) X_{k-1}
        X[k] = padd((1, X[k - 3], 1), (-3, X[k - 2], 2), (9, X[k - 1], 3), (-6, X[k - 1], 1))
    return X


Ak, Bk = extend(REL["A"]), extend(REL["B"])


def v3(x):
    if x == 0:
        return 10**9
    v = 0
    while x % 3 == 0:
        x //= 3
        v += 1
    return v


def g(n):  return (2 * n + 5) // 3 + (1 if n == 0 else 0)
def h(n):  return (2 * n + 8) // 3 + (1 if n == 0 else 0)



print("(1) Lemma 2.2(2): nu(a(k,n)) >= floor((2n-k+3)/3), nu(b(k,n)) >= floor((2n-k+2)/3)")
for X, gam, nm in ((Ak, 3, "A"), (Bk, 2, "B")):
    base = all(v3(c) >= (2 * n - k + gam) // 3 for k in (-1, 0, 1) for n, c in X[k].items())
    allk = all(v3(c) >= (2 * n - k + gam) // 3 for k in range(-1, KMAX + 1) for n, c in X[k].items())
    supp = all(n >= -((d - k) // 3) for k in range(-1, KMAX + 1) for n in X[k] for d in [3 if nm == "A" else 1])
    print(f"    {nm}: k = -1,0,1: {base};  all k <= {KMAX} (via (2.2)): {allk};  support (Lemma 2.2(1)): {supp}")
print("    Lemma 2.2(3): a(1,0) =", Ak[1][0])

# ----------------------------------------------------------------------------- the operators
DEG = 60
Y8 = [comb(j + 7, 7) * 3**j for j in range(DEG + 2)]


def calA(R):            # R: {k: c}  ->  y^8 * sum c_k A_k, correct up to t^DEG
    s = {}
    for k, c in R.items():
        for n, a in Ak[k].items():
            s[n] = s.get(n, 0) + c * a
    out = {}
    for n, x in s.items():
        for j in range(DEG + 1 - n):
            out[n + j] = out.get(n + j, 0) + x * Y8[j]
    return out


def calB(S):            # sum c_k B_k over k <= KMAX: correct for t^j with 3j+1 <= KMAX
    r = {}
    for k, c in S.items():
        if k <= KMAX:
            for n, b in Bk[k].items():
                r[n] = r.get(n, 0) + c * b
    return r


# ----------------------------------------------------------------------------- (2) Corollary 3.2
P1 = {-1: 36, 0: 71 * 81, 1: 2351 * 27, 2: 89 * 3**5, 3: -1975 * 81, 4: 407 * 3**5, 5: -19 * 3**7, 6: 11 * 3**7,
      7: -3**8}
L1q = p0 * ypow(8) * laurent_t(P1)
L1chk = U3(A * laurent_t({-1: 1, 0: 27, 1: 3, 2: 9}))
print("    (back to (0)) Lemma 2.1(2): U_A(t^-1 + 27 + 3t + 9t^2) = p0 y^8 P_1:",
      all(L1chk.coeff(e) == L1q.coeff(e) for e in range(-1, 100)))
S1 = {}
for n, x in P1.items():                                  # y^8 P_1, correct up to t^DEG
    for j in range(DEG + 1 - max(n, 0)):
        S1[n + j] = S1.get(n + j, 0) + x * Y8[j]
print("(2) Corollary 3.2: valuations of P_1:", [v3(P1[k]) for k in range(-1, 8)],
      "  h(-1..7):", [h(k) for k in range(-1, 8)], "  y^8 P_1 in O_0:", all(v3(S1[n]) >= h(n) for n in S1))

# ----------------------------------------------------------------------------- (3) Lemma 3.3
NJ = 10                                                  # rows j = 0..9


def Tcol(n, rows=NJ):  # normalized column n of T
    out = calB(calA({n: 3**g(n)}))
    col = []
    for j in range(rows):
        x = out.get(j, 0)
        assert x % 3**(1 + g(j)) == 0, (j, n)            # Lemma 3.1: the T_jn are integers
        col.append(x // 3**(1 + g(j)))
    return col


def G(j, n):
    lo = max(-1, -((3 - n) // 3))                        # ceil((n-3)/3)
    vals = [max(0, (2 * i - n + 3) // 3) + max(0, (2 * j - i + 2) // 3) for i in range(lo, 3 * j + 2)]
    return g(n) - g(j) - 1 + min(vals) if vals else 10**9


cols = [Tcol(n) for n in range(31)]
print("(3) Lemma 3.3: G(j,n) >= floor(n/2)-1 for j <= 40, n <= 120:",
      all(G(j, n) >= n // 2 - 1 for j in range(41) for n in range(121)),
      "   actual entries, j <= 9, n <= 30:", all(v3(cols[n][j]) >= n // 2 - 1 for j in range(NJ) for n in range(31)))
print("    smallest valuation in columns n = 0..15:", [min(v3(cols[n][j]) for j in range(NJ)) for n in range(16)])

# ----------------------------------------------------------------------------- (4) R_1
R1 = calB({k: v for k, v in S1.items() if k <= KMAX})
c1 = [R1.get(n, 0) for n in range(NJ)]
assert all(c1[n] % 3**(1 + g(n)) == 0 for n in range(NJ))   # R_1 in E_1
e1 = [c1[n] // 3**(1 + g(n)) for n in range(NJ)]
print("(4) R_1 = B(y^8 P_1):  c_0..c_3 =", c1[:4])
print("    c_n = 3^v * u:", [(v3(x), x // 3**v3(x)) for x in c1[:4]], "   e_0..e_3 =", e1[:4])

# ----------------------------------------------------------------------------- (5) Table 1
T81 = [[cols[n][j] % 81 for n in range(NJ)] for j in range(NJ)]
step = lambda e: [sum(T81[j][n] * e[n] for n in range(NJ)) % 81 for j in range(NJ)]
E1 = [x % 81 for x in e1]
E2 = step(E1)
E3 = step(E2)
print("(5) Table 1 (via the matrix T_jn mod 81, n <= 9; the columns n >= 10 vanish mod 81 by Lemma 3.3):")
for nm, E in (("e(R_1)", E1), ("e(R_2)", E2), ("e(R_3)", E3)):
    print(f"      {nm} mod 81 = {E}")
m1 = [3**(6 - g(n)) for n in range(7)]
a_ = [4, 4, 4, 4, 3, 3, 2, 2, 1, 1]
print("    alpha = 1: e_n(R_2) = 7 e_n(R_1) mod 3^(6-g(n)) =", m1, ":",
      all((E2[n] - 7 * E1[n]) % m1[n] == 0 for n in range(7)))
print("    alpha = 2: e_n(R_3) = 7 e_n(R_2) mod 3^(a_n) =", [3**x for x in a_], ":",
      all((E3[n] - 7 * E2[n]) % 3**a_[n] == 0 for n in range(NJ)))
print("    Remark 4.3(a): nu(e_n(D_1)), n <= 6 (capped at 4):", [min(4, v3((E2[n] - 7 * E1[n]) % 81)) for n in range(7)])
print("    Lemma 3.4: max(0, floor(n/2)-1) + a_n =", [max(0, n // 2 - 1) + a_[n] for n in range(NJ)])

# ----------------------------------------------------------------------------- partition numbers modulo 3^14
MOD = 3**14
NN = 40000                                               # c phi_6(n) mod 3^14 for n < NN
assert NN * MOD * MOD < 2**64


def kmul(a, b, n):
    """a*b modulo (3^14, q^n), by packing the coefficients into one big integer (Kronecker substitution)."""
    a = [x % MOD for x in a[:n]]
    b = [x % MOD for x in b[:n]]
    A_ = int.from_bytes(b"".join(x.to_bytes(8, "little") for x in a), "little")
    B_ = int.from_bytes(b"".join(x.to_bytes(8, "little") for x in b), "little")
    P_ = (A_ * B_).to_bytes(8 * (len(a) + len(b)), "little")
    return [int.from_bytes(P_[8 * i:8 * i + 8], "little") % MOD for i in range(n)]


def kinv(a, n):
    """1/a modulo (3^14, q^n), a[0] = 1, by Newton iteration."""
    b, m = [1], 1
    while m < n:
        m = min(2 * m, n)
        ab = kmul(a, b, m)
        e = [(-x) % MOD for x in ab]
        e[0] = (e[0] + 2) % MOD
        b = kmul(b, e, m)
    return b


def theta_phi(mm, n):
    a = [0] * n
    k = 0
    while mm * k * k < n:
        a[mm * k * k] += 1 if k == 0 else 2
        k += 1
    return a


def theta_psi(mm, n):
    a = [0] * n
    k = 0
    while mm * k * (k + 1) // 2 < n:
        a[mm * k * (k + 1) // 2] += 1
        k += 1
    return a


def cphi6_mod(n):
    """c phi_6(0..n-1) modulo 3^14, from (1.1)."""
    sh = lambda a, s_: [0] * s_ + a[:n - s_]
    P1_, P2_, P6_ = theta_phi(1, n), theta_phi(2, n), theta_phi(6, n)
    S1_, S2_, S3_, S4_, S12_ = (theta_psi(k, n) for k in (1, 2, 3, 4, 12))
    phi3 = kmul(kmul(P1_, P1_, n), P1_, n)
    t1 = kmul(kmul(phi3, P2_, n), P6_, n)
    t2 = sh(kmul(kmul(kmul(kmul(S1_, S1_, n), S1_, n), S2_, n), S3_, n), 1)
    t3 = sh(kmul(kmul(phi3, S4_, n), S12_, n), 2)
    num = [(a + 24 * b + 4 * c) % MOD for a, b, c in zip(t1, t2, t3)]
    f3 = [0] * n                                         # (q;q)^3 = sum (-1)^k (2k+1) q^(k(k+1)/2)
    k = 0
    while k * (k + 1) // 2 < n:
        f3[k * (k + 1) // 2] = (-1)**k * (2 * k + 1)
        k += 1
    return kmul(num, kinv(kmul(f3, f3, n), n), n)


cpm = cphi6_mod(NN)
def gf_exact(n):
    """c phi_6(0..n-1) exactly (small n), from (1.1)."""
    def sh(a, s_):
        return [0] * s_ + a[:n - s_]
    P1_, P2_, P6_ = theta_phi(1, n), theta_phi(2, n), theta_phi(6, n)
    S1_, S2_, S3_, S4_, S12_ = (theta_psi(k, n) for k in (1, 2, 3, 4, 12))
    t1 = mul(mul(mul(mul(P1_, P1_, n), P1_, n), P2_, n), P6_, n)
    t2 = sh(mul(mul(mul(mul(S1_, S1_, n), S1_, n), S2_, n), S3_, n), 1)
    t3 = sh(mul(mul(mul(mul(P1_, P1_, n), P1_, n), S4_, n), S12_, n), 2)
    num = [a + 24 * b + 4 * c for a, b, c in zip(t1, t2, t3)]
    e = euler(1, n)
    d = [1] + [0] * (n - 1)
    for _ in range(6):
        d = mul(d, e, n)
    return mul(num, inv(d, n), n)


cpx = gf_exact(120)
assert all((cpx[i] - cpm[i]) % MOD == 0 for i in range(120))

# ----------------------------------------------------------------------------- (6) Table 1 from (1.1)
lam = lambda a: (3**(2 * a + 1) + 1) // 4
mu = lambda a: (7 * 3**(2 * a) + 1) // 4
NQ = NJ


def prod_f(exps, n):
    s_ = [1] + [0] * (n - 1)
    for d, r in exps.items():
        base = euler(d, n)
        if r < 0:
            base, r = inv(base, n), -r
        for _ in range(r):
            s_ = mul(s_, base, n)
    return s_


pie = prod_f({1: 9, 3: 1, 2: -5, 4: -2, 6: -2}, NQ)       # Pi_e
tp = [tpow(n) for n in range(NQ)]


def R_from_data(a):
    """R_alpha = Pi_e F_alpha / p_1, expanded in t, coefficients t^0..t^9 modulo 3^14."""
    F = [cpm[3**(2 * a) * n + lam(a)] for n in range(NQ)]
    Rq = L(0, pie) * L(0, F) * L(p1.o, p1.s[:NQ]).inv()
    rem = L(Rq.o, Rq.s[:NQ])
    out = []
    for n in range(NQ):
        cn = rem.coeff(n) % MOD
        out.append(cn)
        rem = rem + L(tp[n].o, tp[n].s[:NQ]).scale(-cn)
    return out


print("(6) Table 1 from (1.1), via R_alpha = Pi_e F_alpha / p_1 (needs c phi_6(n) mod 3^14 up to n = 7108):")
for a, E in ((1, E1), (2, E2), (3, E3)):
    c = R_from_data(a)
    div = all(c[n] % 3**(a + g(n)) == 0 for n in range(NQ))
    e = [(c[n] // 3**(a + g(n))) % 81 for n in range(NQ)]
    extra = "   c_n = those of (4) mod 3^14: " + str(all((c[n] - c1[n]) % MOD == 0 for n in range(NQ))) if a == 1 else ""
    print(f"    alpha = {a}: R_alpha in E_alpha (n <= 9): {div};  e(R_alpha) mod 81 = {e};  agrees: {e == E}{extra}")

# ----------------------------------------------------------------------------- (7) values and (1.2)
print("(7) Corollary 1.3:  c phi_6(7) =", cpx[7], "= 3^3 *", cpx[7] // 27, "  c phi_6(16) =", cpx[16], "= 3^5 *",
      cpx[16] // 243, "  cofactors prime to 3:", cpx[7] % 81 != 0 and cpx[7] % 27 == 0,
      cpx[16] % 729 != 0 and cpx[16] % 243 == 0)
nG = (NN - 1 - 16) // 27 + 1
nF = (NN - 1 - 7) // 9 + 1
print(f"    (1.2) on data: c phi_6(9n+7) = 0 mod 3^3 for n < {nF}:", all(cpm[9 * n + 7] % 27 == 0 for n in range(nF)),
      f";  c phi_6(27n+16) = 0 mod 3^5 for n < {nG}:", all(cpm[27 * n + 16] % 243 == 0 for n in range(nG)))

# ----------------------------------------------------------------------------- (8) Theorem 1.1, Corollaries 1.2 and 1.3
print("(8) Theorem 1.1, Corollaries 1.2 and 1.3 against (1.1)  (n ranges over all values with index < %d):" % NN)


def vm(x):
    x %= MOD
    return 14 if x == 0 else v3(x)


for nm, st, off, b in (("3^(2a) n + lambda_2a  ", lambda a: 3**(2 * a), lam, 3),
                       ("3^(2a+1) n + mu_a     ", lambda a: 3**(2 * a + 1), mu, 5)):
    fam = {a: [cpm[st(a) * n + off(a)] for n in range((NN - 1 - off(a)) // st(a) + 1)] for a in range(1, 5)}
    for a in range(1, 4):
        k = len(fam[a + 1])
        ratio = all((fam[a + 1][n] - 21 * fam[a][n]) % 3**(a + 7) == 0 for n in range(k))
        tele = all((fam[a][n] - 21**(a - 1) * fam[1][n]) % 3**(a + 6) == 0 for n in range(len(fam[a])))
        tang1 = min(vm(x) for x in fam[a]), vm(fam[a][0])
        tang2 = min(vm(fam[a + 1][n] - 3 * fam[a][n]) for n in range(k)), vm(fam[a + 1][0] - 3 * fam[a][0])
        print(f"    {nm} alpha = {a}: f_(a+1) = 21 f_a mod 3^{a + 7} ({k} values): {ratio};  "
              f"f_a = 21^(a-1) f_1 mod 3^{a + 6}: {tele}")
        print(f"        min nu(f_a) = {tang1[0]}, nu(f_a(0)) = {tang1[1]} (expect {a - 1 + b});  "
              f"min nu(f_(a+1) - 3 f_a) = {tang2[0]}, at n = 0: {tang2[1]} (expect {a + 1 + b})")
