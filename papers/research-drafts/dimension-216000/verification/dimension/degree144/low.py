"""Assume no low nonunit at p omits the other prime among five and seven."""
from itertools import product
from math import gcd, isqrt


def heads(p):
    r = 35 // p
    for s, k, i, a, R in product((1, 2, 3, 4, 6), (-2, -1, 1, 2),
                                  (0, 1, 2), (1, 2, 3, 4), range(0, 70, r*r)):
        T = s*k*k
        if (p-1) % s or T > p:
            continue
        l = p*p - T - R
        d = p * 3**i * 2**a
        if d in (10, 28) or (p == 7 and a == 1):
            continue
        if l <= -p or l % p == 0:
            continue
        if (k - p*d) % r or (k - l*d//p) % p:
            continue
        yield s, k, d, R, l, a, i


def sets(p, H):
    s, k, D, R, l, a, i = H
    A = [2**n * (35//p)**j * 3**b for n, j, b in product(range(3), (1, 2), (1, 2))]
    B = [2**n * (35//p)**j for n, j in product(range(1 if p == 5 else 2, 5), (1, 2))]
    budget = p*s - s*s*k*k

    def choices(L, M):
        vals = []
        for d in sorted(L):
            if gcd(d, D) == 1 or (p == 7 and gcd(d, D) == 2):
                continue
            if s == 1 and 2*gcd(d, D) < p:
                continue
            for u in range(-isqrt(budget), isqrt(budget)+1):
                if (u - s*abs(k)*d) % p:
                    continue
                t = s // gcd(s, u)
                if t*u*u <= budget:
                    vals.append((d, u, t))

        def rec(j, n, z, c):
            if z and (sum(u*d*t for d, u, t in z) + s*abs(k)) % M == 0:
                if all(d not in (15, 75) or sum(v for f, _, v in z if f == d) != 1
                       for d, _, _ in z):
                    yield tuple(z), c, n
            for m in range(j, len(vals)):
                d, u, t = vals[m]
                if c+t*u*u <= budget and n+t <= p-2:
                    yield from rec(m, n+t, z+[(d, u, t)], c+t*u*u)
        return list(rec(0, 0, [], 0))

    return choices(A, 2**a), choices(B, 3**i), budget


def test(p, H):
    s, k, D, R, l, a, i = H
    A, B, budget = sets(p, H)
    n0 = n1 = 0
    for (U, c, n), (V, e, m) in product(A, B):
        if c+e > budget or n+m > p-1:
            continue
        if s == 2 and sum(t for d, u, t in U+V if u % 2) > 2:
            continue
        if n+m == p-1 and s < p-1 and any(abs(u) != s for d, u, t in U+V):
            continue
        n0 += 1
        if c+e == budget:
            total = s*abs(k) + sum(d*u*t for d, u, t in U+V)
            if (total + s*(1 if k > 0 else -1)*D) % (p*D):
                continue
        n1 += 1
        assert p == 7 and D == 252 and V == ((400, 1, 1), (400, 1, 1))
    return n0, n1


if __name__ == "__main__":
    for p in (5, 7):
        for H in heads(p):
            print(p, H[:5], test(p, H))

