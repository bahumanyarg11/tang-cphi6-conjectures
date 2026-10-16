"""c-phi-6(n) mod 3^K via the Baruah–Sarmah theta formula (1.4), with a brute-force sanity check."""
import itertools, sys, time
import numpy as np
from flint import nmod_poly

K = 14
MOD = 3 ** K


def theta_phi(N, step=1):      # phi(q^step) = sum_{n in Z} q^{step n^2}
    c = [0] * N
    n = 0
    while step * n * n < N:
        c[step * n * n] += 1 if n == 0 else 2
        n += 1
    return c


def theta_psi(N, step=1):      # psi(q^step) = sum_{n>=0} q^{step n(n+1)/2}
    c = [0] * N
    n = 0
    while step * n * (n + 1) // 2 < N:
        c[step * n * (n + 1) // 2] += 1
        n += 1
    return c


def euler(N):                  # (q;q)_inf
    c = [0] * N
    k = 0
    while True:
        done = True
        for kk in ([k] if k == 0 else [k, -k]):
            e = kk * (3 * kk - 1) // 2
            if e < N:
                c[e] += -1 if kk % 2 else 1
                done = False
        if done and k > 0:
            break
        k += 1
    return c


def cphi6(N):
    P = lambda c: nmod_poly([x % MOD for x in c], MOD)
    m = lambda a, b: a.mul_low(b, N)
    shift = lambda a, s: nmod_poly([0] * s + a.coeffs(), MOD).truncate(N)
    ph, ph2, ph6 = P(theta_phi(N)), P(theta_phi(N, 2)), P(theta_phi(N, 6))
    ps, ps2, ps3 = P(theta_psi(N)), P(theta_psi(N, 2)), P(theta_psi(N, 3))
    ps4, ps12 = P(theta_psi(N, 4)), P(theta_psi(N, 12))
    ph3 = m(m(ph, ph), ph)
    T1 = m(m(ph3, ph2), ph6)
    T2 = shift(m(m(m(m(ps, ps), ps), ps2), ps3) * 24, 1)
    T3 = shift(m(m(ph3, ps4), ps12) * 4, 2)
    E6 = P(euler(N)).pow_trunc(6, N)
    Einv = E6.inverse_series_trunc(N)
    G = m(T1 + T2 + T3, Einv)
    c = [int(x) for x in G.coeffs()] + [0] * (N - G.length())
    return c[:N]


def brute(Nb):                 # Andrews: (q;q)^-6 * sum_{m in Z^5} q^{Q(m)}
    th = [0] * Nb
    B = int((2 * Nb) ** 0.5) + 2
    for m in itertools.product(range(-B, B + 1), repeat=5):
        Qv = sum(x * x for x in m) + sum(m[a] * m[b] for a in range(5) for b in range(a + 1, 5))
        if Qv < Nb:
            th[Qv] += 1
    P = nmod_poly([x % MOD for x in th], MOD)
    E6 = nmod_poly([x % MOD for x in euler(Nb)], MOD).pow_trunc(6, Nb)
    G = P.mul_low(E6.inverse_series_trunc(Nb), Nb)
    return [int(x) for x in G.coeffs()]


if __name__ == "__main__":
    b = brute(14)
    c = cphi6(14)
    print("brute  :", b)
    print("formula:", c)
    assert b == c[:len(b)], "formula mismatch"
    t = time.time()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
    c = cphi6(N)
    np.save(f"cphi6_mod3^{K}_N{N}.npy", np.array(c, dtype=np.int64))
    print(f"computed {N} coefficients mod 3^{K} in {time.time() - t:.1f}s")
