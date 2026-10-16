import itertools, math
A = {9: 9, 4: 2, 2: 5, 36: -2, 18: -5, 1: -9}
D3 = [3, 6, 9, 12, 18, 36]
def newman(r, N=36):
    s0 = sum(r.values())
    s1 = sum(d * e for d, e in r.items())
    s2 = sum((N // d) * e for d, e in r.items())
    prod_num, prod_den = 1, 1
    P = 1
    for d, e in r.items():
        P *= d ** e if e >= 0 else 1
    # square test on rational prod d^e
    from fractions import Fraction
    q = Fraction(1)
    for d, e in r.items():
        q *= Fraction(d) ** e
    issq = all(int(math.isqrt(x)) ** 2 == x for x in (q.numerator, q.denominator))
    return s0 == 0 and s1 % 24 == 0 and s2 % 24 == 0 and issq
assert newman(A)
sols = []
R = range(-6, 7)
for s in itertools.product(R, repeat=6):
    if sum(s) != 0:
        continue
    h = dict(zip(D3, s))
    o = sum(d * e for d, e in h.items())
    if o % 24:
        continue
    if (o // 24) % 3 != 2:      # order of h == -1 mod 3
        continue
    Ap = dict(A)
    for d, e in h.items():
        Ap[d] = Ap.get(d, 0) + e
    Ap = {d: e for d, e in Ap.items() if e}
    if newman(Ap):
        sols.append((sum(abs(x) for x in s), o // 24, h))
sols.sort(key=lambda x: (x[0], abs(x[1])))
for c, o, h in sols[:12]:
    print("cost", c, "ord(h)", o, {d: e for d, e in h.items() if e})
print(len(sols), "solutions")
