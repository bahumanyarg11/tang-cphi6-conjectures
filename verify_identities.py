#!/usr/bin/env python3
"""
verify_identities.py -- rigorous proofs (valence formula / Sturm-type bound on X_0(12))
of the 27 fundamental relations

    U_3(X * u * y^m * t^k) = v * y^(3m+a) * P_{op,m,k}(t),   op in {A, B, A'}, m in {0,1,2}, k in {-1,0,1},

    (X, u, v, a) = (A, p1, p0, 8), (B, p0, p1, 0), (A', p1, p1, 7),

with P_{op,m,k} the Laurent polynomials returned by machine.base_relation(op, m, k).
The mathematics (lemmas, citations, cusp tables) is written up in IDENTITY_PROOFS.md.

Method.  Every identity is put in the form  G := sum_i c_i * T_i = 0  where each term T_i is either
  * an eta quotient that is a modular function on Gamma_0(12)              (kind "eta"), or
  * U_3 of an eta quotient that is a modular function on Gamma_0(36)       (kind "U3").
G is then a modular function on Gamma_0(12), holomorphic on the upper half plane.  If G != 0,
the valence formula gives  sum_{cusps s} ord_s(G) <= 0, so

    ord_inf(G) <= - sum_{s != inf} ord_s(G) <= - sum_{s != inf} L_s =: Bnd,

where L_s <= ord_s(G) is computed as min_i (lower bound for ord_s(T_i)):
  * eta terms: Ligozat's exact formula;
  * U3 terms:  Lemma U (IDENTITY_PROOFS.md):
        ord_{1/c}(U_3 f) >= ceil( w_12(1/c) * min_{lam=0,1,2} sum_delta r_delta gcd(delta(1+lam c), 3c)^2 / (72 delta) ),
    computed by two independent routes (direct eta-leading-exponent formula, and Hermite normal
    form + Ligozat on Gamma_0(36)); the script asserts they agree.
Hence: if the q-expansion of G has zero coefficients for all exponents <= Bnd, then G = 0.
All q-expansions are computed exactly over Z (python-flint), independently of etalib.py.

Run:  python3 verify_identities.py [--details] [--no-numeric]     (about 15 s; numeric part needs mpmath)
"""
import sys
import time
from fractions import Fraction as Fr
from math import gcd, ceil

from flint import fmpz_poly

EXTRA = 300          # coefficients checked beyond the bound (redundancy only; the proof needs <= Bnd)

# ----------------------------------------------------------------------------------------------
# eta quotients:  dict delta -> r_delta   meaning  prod_delta eta(delta*tau)^r_delta
# ----------------------------------------------------------------------------------------------

def eq(*terms):
    """eq((e1, r1), (e2, r2), ...) = r1^e1 * r2^e2 * ...  (eta quotients as exponent dicts)."""
    out = {}
    for e, r in terms:
        for d, x in r.items():
            out[d] = out.get(d, 0) + e * x
    return {d: x for d, x in sorted(out.items()) if x}


ONE = {}
T = {12: 4, 2: 2, 6: -2, 4: -4}                              # t
Y = {4: 3, 3: 1, 12: -1, 1: -3}                              # y = 1/(1-3t)
P0 = {12: 4, 3: 12, 2: 8, 6: -8, 4: -12, 1: -4}              # p0 = (1+t)^4
P1 = {12: 2, 3: 6, 2: 4, 6: -4, 4: -6, 1: -2}                # p1 = (1+t)^2
A = {9: 9, 4: 2, 2: 5, 36: -2, 18: -5, 1: -9}
Bq = {9: 1, 2: 2, 18: -2, 1: -1}
Ap = eq((1, A), (1, {3: 3, 6: -1, 9: -1, 18: -1}))           # A' = A eta3^3/(eta6 eta9 eta18)

OPS = {"A": (A, P1, P0, 8), "B": (Bq, P0, P1, 0), "Ap": (Ap, P1, P1, 7)}
NAMED = [("t", T, 12), ("y", Y, 12), ("p0", P0, 12), ("p1", P1, 12),
         ("A", A, 36), ("B", Bq, 36), ("A'", Ap, 36)]


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def phi(n):
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def is_rational_square(x):
    x = Fr(x)
    def sq(n):
        r = int(round(n ** 0.5))
        for s in (r - 1, r, r + 1):
            if s >= 0 and s * s == n:
                return True
        return False
    return x > 0 and sq(x.numerator) and sq(x.denominator)


def newman(r, N):
    """Newman / Gordon-Hughes / Ligozat conditions (Ono, Web of Modularity, Thm 1.64) for
    prod eta(delta tau)^r_delta to be a modular FUNCTION (weight 0, trivial character) on Gamma_0(N)."""
    prod = Fr(1)
    for d, x in r.items():
        prod *= Fr(d) ** x
    return (all(N % d == 0 for d in r)
            and sum(r.values()) == 0
            and sum(d * x for d, x in r.items()) % 24 == 0
            and sum((N // d) * x for d, x in r.items()) % 24 == 0
            and is_rational_square(prod))


def cusps(N):
    """Cusp classes of Gamma_0(N) grouped by denominator d | N: (d, number of cusps a/d)."""
    return [(d, phi(gcd(d, N // d))) for d in divisors(N)]


def width(N, d):
    """Width of a cusp a/c of Gamma_0(N) with gcd(c, N) = d."""
    return N // gcd(d * d, N)


def ligozat(r, N, d):
    """Order of the eta quotient r at a cusp c/d of Gamma_0(N) (d | N), in the local uniformizer
    q^(1/width)  [Ligozat 1975; Ono, Thm 1.65]."""
    v = Fr(N, 24) * sum(Fr(gcd(d, de) ** 2 * x, gcd(d, N // d) * d * de) for de, x in r.items())
    assert v.denominator == 1, (r, N, d, v)
    return int(v)


def eta_lead_exponent(r, p, s, n):
    """q-exponent of the leading term of tau -> f(M tau), f = prod eta(delta tau)^r_delta, for an
    integer matrix M with first column (p, s) and det n > 0.  For each delta, diag(delta,1) M has
    first column (delta p, s) and det delta n; writing it as gamma' [[a, b], [0, delta n / a]] with
    gamma' in SL2(Z), a = gcd(delta p, s), eta(delta M tau) = (root of unity)(automorphy factor)
    eta((a tau + b)/(delta n/a)) whose q-exponent is a^2/(24 delta n).  (Automorphy factors cancel
    to a constant when sum r = 0, see IDENTITY_PROOFS.md.)"""
    return sum(Fr(x * gcd(de * p, s) ** 2, 24 * de * n) for de, x in r.items())


def xgcd(a, b):
    if b == 0:
        return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = xgcd(b, a % b)
    return g, y, x - (a // b) * y


def u3_exponents(r, c):
    """For f = eta quotient r (modular function on Gamma_0(36)) and gamma = [[1,0],[c,1]]:
    the exact q-exponents e_lam of the three summands f(M_lam gamma tau), M_lam = [[1,lam],[0,3]],
    of U_3 f(gamma tau) = (1/3) sum_lam f(M_lam gamma tau).  Two independent routes; must agree."""
    out = []
    for lam in range(3):
        p, s = 1 + lam * c, 3 * c                       # first column of M_lam gamma; det = 3
        e1 = eta_lead_exponent(r, p, s, 3)              # route 1
        # route 2: M_lam gamma = gamma_lam [[al, be], [0, de]] (Hermite), then Ligozat on Gamma_0(36)
        M = ((1 + lam * c, lam), (3 * c, 3))
        al = gcd(M[0][0], M[1][0])
        a2, c2 = M[0][0] // al, M[1][0] // al
        g, x, yy = xgcd(a2, c2)                          # x a2 + yy c2 = 1  ->  gamma_lam = [[a2, -yy], [c2, x]]
        assert g == 1
        b2, d2 = -yy, x
        assert a2 * d2 - b2 * c2 == 1
        inv = ((d2, -b2), (-c2, a2))
        Tm = [[sum(inv[i][k] * M[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        assert Tm[1][0] == 0 and Tm[0][0] == al and Tm[0][0] * Tm[1][1] == 3
        dd = gcd(c2, 36)
        e2 = Fr(ligozat(r, 36, dd), width(36, dd)) * Fr(Tm[0][0], Tm[1][1])
        assert e1 == e2, (r, c, lam, e1, e2)
        out.append(e1)
    return out


def u3_lower_bound(r, c):
    """Lemma U: lower bound for ord_{1/c}(U_3 f) on Gamma_0(12), in the local uniformizer."""
    assert newman(r, 36)
    return ceil(width(12, c) * min(u3_exponents(r, c)))


# ----------------------------------------------------------------------------------------------
# exact q-expansions (independent of etalib.py)
# ----------------------------------------------------------------------------------------------
_EC = {}


def euler(M, inverse=False):
    """prod_{n>=1}(1-q^n) (or its inverse, sum p(n) q^n) mod q^M, as fmpz_poly."""
    key = (M, inverse)
    if key in _EC:
        return _EC[key]
    if not inverse:
        c = [0] * M
        k = 0
        while True:
            hit = False
            for kk in ([0] if k == 0 else [k, -k]):
                e = kk * (3 * kk - 1) // 2
                if e < M:
                    c[e] += -1 if kk % 2 else 1
                    hit = True
            if not hit and k > 0:
                break
            k += 1
    else:
        c = [0] * M
        c[0] = 1
        pent = []
        k = 1
        while k * (3 * k - 1) // 2 < M:
            s = 1 if k % 2 else -1
            pent.append((k * (3 * k - 1) // 2, s))
            pent.append((k * (3 * k + 1) // 2, s))
            k += 1
        for n in range(1, M):
            c[n] = sum(s * c[n - g] for g, s in pent if g <= n)
    _EC[key] = fmpz_poly(c)
    return _EC[key]


def eta_series(r, hi):
    """Exact q-expansion of the eta quotient r: dict exponent -> coefficient for exponents <= hi."""
    num = sum(d * x for d, x in r.items())
    assert num % 24 == 0
    o = num // 24
    M = hi - o + 1
    if M <= 0:
        return {}
    acc = fmpz_poly([1])
    for d, x in r.items():
        base = euler((M - 1) // d + 1, inverse=(x < 0)).inflate(d).truncate(M)
        acc = acc.mul_low(base.pow_trunc(abs(x), M), M)
    return {o + i: int(v) for i, v in enumerate(acc.coeffs()) if v}


def term_series(kind, r, hi):
    if kind == "eta":
        return eta_series(r, hi)
    f = eta_series(r, 3 * hi)                      # U_3: coefficient of q^n is that of q^(3n) in f
    return {e // 3: v for e, v in f.items() if e % 3 == 0}


def term_low(kind, r):
    o = Fr(sum(d * x for d, x in r.items()), 24)
    return int(o) if kind == "eta" else ceil(o / 3)


# ----------------------------------------------------------------------------------------------
# the prover
# ----------------------------------------------------------------------------------------------

def prove(terms, N=12, extra=EXTRA):
    """terms: list of (coef, kind, r).  Claim: sum coef * term = 0 as functions on H.
    Returns dict with bound, number of coefficients checked, first nonzero exponent (if any), status."""
    terms = [(c, k, r) for c, k, r in terms if c != 0]
    if any(k == "U3" for _, k, _ in terms):
        assert N == 12
    for c, k, r in terms:
        assert newman(r, 36 if k == "U3" else N), (k, r)
    cl = cusps(N)
    L = {}
    for d, mult in cl:
        L[d] = min((ligozat(r, N, d) if k == "eta" else u3_lower_bound(r, d)) for _, k, r in terms)
    bound = -sum(mult * L[d] for d, mult in cl if d != N)
    lo = min(term_low(k, r) for _, k, r in terms)
    hi = max(bound, lo) + extra
    G = {}
    for c, k, r in terms:
        for e, v in term_series(k, r, hi).items():
            G[e] = G.get(e, 0) + c * v
    nz = sorted(e for e, v in G.items() if v and e <= hi)
    first = nz[0] if nz else None
    proven = first is None or first > bound      # no nonzero coefficient at exponents <= bound
    if first is not None and first <= bound:
        status = "FAIL"
    elif first is None:
        status = "PROVEN"
    else:   # nonzero coefficient beyond the bound would contradict the valence formula
        status = "INCONSISTENT"
    return dict(L=L, bound=bound, lo=lo, hi=hi, checked=hi - lo + 1, first=first, status=status)


def identity_terms(op, m, k, P):
    """G = U_3(X u y^m t^k) - sum_j P_j * v y^(3m+a) t^j."""
    X, u, v, a = OPS[op]
    f = eq((1, X), (1, u), (m, Y), (k, T))
    terms = [(1, "U3", f)]
    for j, cj in sorted(P.items()):
        terms.append((-cj, "eta", eq((1, v), (3 * m + a, Y), (j, T))))
    return f, terms


def numeric_checks():
    """Independent floating-point validation (not part of the proof):
    (a) Lemma U's key ingredient: for every delta | 36, cusp 1/c of Gamma_0(12) and lam in {0,1,2},
        the q-exponent of eta(delta M_lam gamma tau)/eta(M_lam gamma tau) predicted by
        eta_lead_exponent is compared with the numerical slope of log|.| along tau = iY, Y -> oo.
        Since every weight-0 eta quotient is a product of such ratios, this validates the exponents
        e_lam used in Lemma U for ALL weight-0 eta quotients of level 36.
    (b) each of the 27 identities is evaluated numerically at 6 points of H (one near each cusp
        region), with U_3 computed from its definition (1/3) sum_lam f((tau+lam)/3)."""
    import mpmath as mp
    mp.mp.dps = 60

    def eta(z):
        """Dedekind eta via SL2(Z) reduction: eta(z+n) = e^(pi i n/12) eta(z), eta(-1/z) = sqrt(-iz) eta(z)."""
        fac = mp.mpc(1)
        while True:
            n = int(mp.nint(z.real))
            z = z - n
            fac *= mp.expjpi(mp.mpf(n) / 12)
            if abs(z) >= 1 or z.imag > mp.mpf("0.8"):
                return fac * mp.eta(z)
            fac /= mp.sqrt(-1j * z)          # eta(z) = eta(-1/z) / sqrt(-iz)
            z = -1 / z

    def ev(r, z):
        out = mp.mpf(1)
        for d, x in r.items():
            out *= eta(d * z) ** x
        return out

    worst = mp.mpf(0)
    Y1, Y2 = mp.mpf(400), mp.mpf(401)
    for c in divisors(12):
        for lam in range(3):
            def lg(de, Yv):
                tau = mp.mpc(0, Yv)
                z = ((1 + lam * c) * tau + lam) / (3 * c * tau + 3)
                return mp.log(abs(eta(de * z))) - mp.log(abs(eta(z)))
            for de in divisors(36)[1:]:
                pred = eta_lead_exponent({de: 1, 1: -1}, 1 + lam * c, 3 * c, 3)
                slope = -(lg(de, Y2) - lg(de, Y1)) / (2 * mp.pi)
                worst = max(worst, abs(slope - (pred.numerator / mp.mpf(pred.denominator))))
    ok_a = worst < mp.mpf(10) ** -6
    print(f"  numeric (a): eta-ratio leading exponents at all 6 cusps x 3 lam x 8 deltas: "
          f"max |slope - predicted| = {mp.nstr(worst, 3)}  -> {'OK' if ok_a else 'MISMATCH'}")
    import machine
    worst_b = mp.mpf(0)
    pts = []
    for c in divisors(12):
        tau = mp.mpc("0.1234", "0.8")
        pts.append(tau / (c * tau + 1))                    # gamma_c(tau), gamma_c = [[1,0],[c,1]]
    for op, (X, u, v, a) in OPS.items():
        for m in range(3):
            for k in (-1, 0, 1):
                P = machine.base_relation(op, m, k)
                f = eq((1, X), (1, u), (m, Y), (k, T))
                for z in pts:
                    lhs = sum(ev(f, (z + lam) / 3) for lam in range(3)) / 3
                    tz = ev(T, z)
                    rhs = ev(eq((1, v), (3 * m + a, Y)), z) * sum(cj * tz ** j for j, cj in P.items())
                    worst_b = max(worst_b, abs(lhs - rhs) / max(abs(lhs), abs(rhs)))
    ok_b = worst_b < mp.mpf(10) ** -30
    print(f"  numeric (b): 27 identities at 6 points of H (U3 from its definition): "
          f"max relative error = {mp.nstr(worst_b, 3)}  -> {'OK' if ok_b else 'MISMATCH'}")
    return ok_a and ok_b


def main():
    t0 = time.time()
    ok_all = True

    print("=" * 96)
    print("0. Modularity (Newman) and cusp orders (Ligozat), local uniformizers")
    print("=" * 96)
    for name, r, N in NAMED:
        assert newman(r, N), name
        cl = cusps(N)
        ords = [ligozat(r, N, d) for d, _ in cl]
        assert sum(mult * o for (d, mult), o in zip(cl, ords)) == 0, name
        print(f"  {name:3s} on Gamma0({N}):  " + "  ".join(f"1/{d}:{o:+d}" + (f"(x{m})" if m > 1 else "")
                                                       for (d, m), o in zip(cl, ords)))
    print("  (Gamma0(12) cusp widths: " + ", ".join(f"1/{d}:{width(12, d)}" for d, _ in cusps(12)) + ")")

    # ------------------------------------------------------------------------------------------
    print()
    print("=" * 96)
    print("1. Validation of the machinery on known identities")
    print("=" * 96)
    val = []
    # y (1 - 3t) = 1
    val.append(("y - 3yt - 1 = 0  [y=1/(1-3t)]", 12,
                [(1, "eta", Y), (-3, "eta", eq((1, Y), (1, T))), (-1, "eta", ONE)]))
    # p0 = (1+t)^4, p1 = (1+t)^2
    val.append(("p0 = (1+t)^4", 12, [(1, "eta", P0)] + [(-c, "eta", eq((j, T))) for j, c in enumerate([1, 4, 6, 4, 1])]))
    val.append(("p1 = (1+t)^2", 12, [(1, "eta", P1)] + [(-c, "eta", eq((j, T))) for j, c in enumerate([1, 2, 1])]))
    # Lemma 3.2 of Chen-Yin:  U3(t) = 3t^3 - 2t,  U3(t^-1) = t
    val.append(("U3(t) = 3t^3 - 2t", 12, [(1, "U3", T), (-3, "eta", eq((3, T))), (2, "eta", T)]))
    val.append(("U3(1/t) = t", 12, [(1, "U3", eq((-1, T))), (-1, "eta", T)]))
    # Chen-Yin (3.2): L1 = U_A(L0) = U3(A (t^-1 + 27 + 3t + 9t^2)) = y^8 p0 (...)
    L1P = {-1: 4 * 9, 0: 71 * 81, 1: 2351 * 27, 2: 89 * 243, 3: -1975 * 81, 4: 407 * 243,
           5: -19 * 3 ** 7, 6: 11 * 3 ** 7, 7: -3 ** 8}
    L1terms = [(c, "U3", eq((1, A), (j, T))) for j, c in {-1: 1, 0: 27, 1: 3, 2: 9}.items()]
    L1terms += [(-c, "eta", eq((1, P0), (8, Y), (j, T))) for j, c in L1P.items()]
    val.append(("Chen-Yin (3.2): U_A(L0) = y^8 p0 (36/t + 5751 + ... - 3^8 t^7)", 12, L1terms))
    for name, N, terms in val:
        res = prove(terms, N)
        ok_all &= res["status"] == "PROVEN"
        print(f"  [{res['status']:6s}] {name:62s} bound={res['bound']:3d}  checked {res['checked']} coeffs")

    L0_ok = check_L0()
    ok_all &= L0_ok
    # Chen-Yin Lemma 3.4 (cubic for y_lam = y((tau+lam)/3)) is an algebraic consequence of Lemma 3.2
    # (proved above via U3(t), U3(1/t) and prod t_lam = t) and of y = 1/(1-3t):
    import sympy as sp
    Xs, ts, ys = sp.symbols("X t y")
    pcub = lambda Z: Z ** 3 + (-9 * ts ** 3 + 6 * ts) * Z ** 2 + 3 * ts ** 2 * Z - ts
    Q = (Xs ** 3 * pcub((Xs - 1) / (3 * Xs)) / pcub(sp.Rational(1, 3))).subs(ts, (ys - 1) / (3 * ys))
    target = Xs ** 3 + (-16 * ys ** 3 + 12 * ys ** 2 + 3 * ys - 2) * Xs ** 2 + (8 * ys ** 3 - 3 * ys ** 2 - 3 * ys + 1) * Xs - ys ** 3
    ok34 = sp.simplify(sp.together(Q - target)) == 0
    ok_all &= ok34
    print(f"  [{'PROVEN' if ok34 else 'FAIL':6s}] {'Chen-Yin Lemma 3.4 (b0,b1,b2) from Lemma 3.2 + y=1/(1-3t)':62s} (exact algebra, sympy)")

    # Validation of the bound with FALSE identities
    print()
    print("  False identities (must FAIL, with first nonzero coefficient at exponent <= bound):")
    import machine
    nfalse = 0
    for op in OPS:
        for m in range(3):
            for k in (-1, 0, 1):
                P = machine.base_relation(op, m, k)
                kmax, kmin = max(P), min(P)
                perturbs = {
                    "top coeff +1": {**P, kmax: P[kmax] + 1},
                    "bottom coeff +1": {**P, kmin: P[kmin] + 1},
                    "middle coeff +3^10": {**P, (kmin + kmax) // 2: P.get((kmin + kmax) // 2, 0) + 3 ** 10},
                    "+ t^(kmax+1)": {**P, kmax + 1: 1},
                    "+ 3^20 t^(kmax+1)": {**P, kmax + 1: 3 ** 20},
                }
                for pname, Q in perturbs.items():
                    Q = {e: c for e, c in Q.items() if c}
                    _, terms = identity_terms(op, m, k, Q)
                    res = prove(terms, 12, extra=5)
                    nfalse += 1
                    if res["status"] != "FAIL":
                        ok_all = False
                        print(f"    !! {op} m={m} k={k} [{pname}] not rejected: {res}")
    print(f"    {nfalse} perturbed (false) identities tested: all rejected = {ok_all}")
    edge = []
    for op in OPS:
        P = machine.base_relation(op, 0, 0)
        kmax = max(P)
        _, terms = identity_terms(op, 0, 0, {**P, kmax + 1: 1})
        r = prove(terms, 12, extra=5)
        edge.append(f"{op}: bound={r['bound']}, first nonzero at q^{r['first']}")
    print("    sharpness (adding t^(kmax+1), m=k=0): " + "; ".join(edge))
    if "--no-numeric" not in sys.argv:
        print()
        ok_all &= numeric_checks()

    # ------------------------------------------------------------------------------------------
    print()
    print("=" * 96)
    print("2. The 27 fundamental relations  U3(X u y^m t^k) = v y^(3m+a) P(t)")
    print("=" * 96)
    hdr = f"{'op':3s} {'m':>2s} {'k':>3s} {'deg P':>9s}  {'L_1':>4s} {'L_1/2':>5s} {'L_1/3':>5s} {'L_1/4':>5s} {'L_1/6':>5s}  {'bound B':>7s} {'checked':>8s}  status"
    print(hdr)
    print("-" * len(hdr))
    maxB = 0
    rows = []
    for op in OPS:
        for m in range(3):
            for k in (-1, 0, 1):
                P = machine.base_relation(op, m, k)
                f, terms = identity_terms(op, m, k, P)
                res = prove(terms, 12)
                X, u, v, a = OPS[op]
                # consistency: at cusps where ord t != 0 the RHS order is exact, and the U3 lower
                # bound must not exceed it (otherwise Lemma U would be contradicted)
                vy = eq((1, v), (3 * m + a, Y))
                for d, exact in ((4, ligozat(vy, 12, 4) - max(P)), (12, ligozat(vy, 12, 12) + min(P))):
                    lb = u3_lower_bound(f, d)
                    if res["status"] == "PROVEN" and lb > exact:
                        res["status"] = "INCONSISTENT"
                maxB = max(maxB, res["bound"])
                ok_all &= res["status"] == "PROVEN"
                L = res["L"]
                print(f"{op:3s} {m:2d} {k:3d} {str((min(P), max(P))):>9s}  "
                      f"{L[1]:4d} {L[2]:5d} {L[3]:5d} {L[4]:5d} {L[6]:5d}  {res['bound']:7d} {res['checked']:8d}  {res['status']}")
                rows.append((op, m, k, res))
    if "--details" in sys.argv:
        print()
        print("Details: f = X u y^m t^k (eta exponents), Lemma-U lower bounds for ord_s U3(f), exact ord_s(v y^(3m+a)),")
        print("and the exact ord_s of the RHS at s = 1/4, inf (where ord t != 0) -- the Lemma-U bound must be <= it.")
        for op, m, k, res in rows:
            X, u, v, a = OPS[op]
            P = machine.base_relation(op, m, k)
            f = eq((1, X), (1, u), (m, Y), (k, T))
            vy = eq((1, v), (3 * m + a, Y))
            lu = {d: u3_lower_bound(f, d) for d in divisors(12)}
            ov = {d: ligozat(vy, 12, d) for d in divisors(12)}
            ex4, exinf = ov[4] - max(P), ov[12] + min(P)
            print(f"  {op:2s} m={m} k={k:2d}  f={f}")
            print(f"      U3 lower bnd: " + " ".join(f"1/{d}:{lu[d]:+d}" for d in divisors(12))
                  + "   ord v y^e: " + " ".join(f"1/{d}:{ov[d]:+d}" for d in divisors(12))
                  + f"   exact RHS ord at 1/4: {ex4:+d} (bnd {lu[4]:+d}), at inf: {exinf:+d} (bnd {lu[12]:+d})")
    print("-" * len(hdr))
    print(f"(L_s = lower bound for ord_s(G), G = U3(...) - v y^(3m+a) P(t), at the cusps s != inf of X0(12);")
    print(f" B = -sum L_s; checked = number of q-coefficients of G verified to vanish, exponents lo..B+{EXTRA})")
    print(f"largest bound needed: B = {maxB}")
    print(f"ALL 27 PROVEN: {all(r['status'] == 'PROVEN' for *_, r in rows)}   (all checks ok: {ok_all})   "
          f"[{time.time() - t0:.1f}s]")
    return 0 if ok_all else 1


def check_L0():
    """Chen-Yin Def. 2.3 / Sec. 3:  L0 = t^-1 + 27 + 3t + 9t^2, proved on Gamma_0(24) by the same method.
    Def. 2.3 reads  L0 = E1 + 24 + 4 E2  (the PDF text layer of refs/cy1.txt garbles the layout);
    we re-derive E1, E2 and the constant 24 from Baruah-Sarmah's generating function
       sum cphi6(n) q^n = f1^-6 [ phi(q)^3 phi(q^2) phi(q^6) + 24 q psi(q)^3 psi(q^2) psi(q^3)
                                  + 4 q^2 phi(q)^3 psi(q^4) psi(q^12) ]
    times the normalising eta quotient norm := E1 / (eta form of the first term);
    the three terms must become E1, the constant 1, and E2."""
    E1 = {12: 5, 3: 1, 2: 8, 24: -2, 8: -2, 6: -4, 4: -3, 1: -3}
    E2 = {24: 2, 8: 2, 3: 1, 2: 10, 12: -1, 6: -2, 4: -9, 1: -3}
    phi = lambda s: {2 * s: 5, s: -2, 4 * s: -2}        # eta form of phi(q^s)   (q-power 0)
    psi = lambda s: {2 * s: 2, s: -1}                   # eta form of q^(s/8) psi(q^s)
    S1 = eq((3, phi(1)), (1, phi(2)), (1, phi(6)), (-6, {1: 1}))
    S2 = eq((3, psi(1)), (1, psi(2)), (1, psi(3)), (-6, {1: 1}))
    S3 = eq((3, phi(1)), (1, psi(4)), (1, psi(12)), (-6, {1: 1}))
    norm = eq((1, E1), (-1, S1))
    assert eq((1, norm), (1, S2)) == ONE and eq((1, norm), (1, S3)) == E2
    terms = [(1, "eta", E1), (24, "eta", ONE), (4, "eta", E2),
             (-1, "eta", eq((-1, T))), (-27, "eta", ONE), (-3, "eta", T), (-9, "eta", eq((2, T)))]
    res = prove(terms, 24)
    print(f"  [{res['status']:6s}] {'L0 = E1 + 24 + 4E2 = t^-1 + 27 + 3t + 9t^2  (on Gamma0(24))':62s} "
          f"bound={res['bound']:3d}  checked {res['checked']} coeffs")
    return res["status"] == "PROVEN"


if __name__ == "__main__":
    sys.exit(main())
