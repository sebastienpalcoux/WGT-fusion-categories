"""Dyadic principal intersection at seven, valuation eight.
A symmetric 3x3 matrix is stored as (00,01,02,11,12,22).
"""
from itertools import combinations, product
from math import gcd, isqrt


def semidefinite(A):
    a, b, c, d, e, f = A
    return (min(a, d, f) >= 0 and a*d >= b*b and a*f >= c*c and d*f >= e*e
            and a*d*f + 2*b*c*e >= a*e*e + d*c*c + f*b*b)


def gram(k, a, b, c):
    """144 I - (L-4 I)^2."""
    k -= 4
    a -= 4
    c -= 4
    return (46-k*k, -7*(k+a+b), -7*(k+b+c), 95-a*a-b*b, -49-b*(a+c), 95-b*b-c*c)


def subtract(G, v):
    a, b, c = v
    return tuple(x-y for x, y in zip(G, (a*a, a*b, a*c, b*b, b*c, c*c)))


def signed(L):
    return [i*j for i in L for j in (-1, 1)]


def heads():
    for k, a, b, c in product(range(-1, 10, 2), range(-5, 14, 2),
                              range(-9, 10, 2), range(-5, 14, 2)):
        R = gram(k, a, b, c)
        if min(R[0], R[3], R[5]) < 1 or not semidefinite(R):
            continue
        for x in signed((35, 175, 245, 1225)):
            if (k + 7*x - 1) % 3 or (7 + (a-1)*x) % 3 or (7 + b*x) % 3:
                continue
            for y in signed((21, 63, 147, 441)):
                if (7 + b*x) % (9 if y % 9 == 0 else 3) or (7 + b*y) % 5:
                    continue
                for u in (16, -8):
                    if (k + 7*y - u) % 5 or (7 + (c-u)*y) % 5:
                        continue
                    if (k + 14*y + c*y*y - u*(1+y*y)) % 25:
                        continue
                    yield (k, a, b, c, x, y, u), R


def vectors(M, R):
    _, _, _, _, x, y, _ = M
    for h in (1, 2, 4):
        for p in range(h, isqrt(R[0])+1, 2*h):
            for q in signed(range(h, isqrt(R[3])+1, 2*h)):
                if (p+x*q) % 3:
                    continue
                for r in signed(range(h, isqrt(R[5])+1, 2*h)):
                    if (p+y*r) % 5:
                        continue
                    v = p, q, r
                    if semidefinite(subtract(R, v)):
                        yield h, v, (p+x*q) % 9 == 0


def tails(M, R):
    V = list(vectors(M, R))

    def rec(lo, z, G):
        if (sum(h == 1 for h, v, t in z) % 2 == 1
                and all(t or h != 1 or z.count((h, v, t)) != 1 for h, v, t in z)):
            yield [v for h, v, t in z], G
        for i in range(lo, len(V)):
            h, v, t = V[i]
            Q = subtract(G, v)
            if semidefinite(Q):
                yield from rec(i, z + [V[i]], Q)
    return rec(0, [], R)


def matvec(M, v):
    return tuple(sum(x*y for x, y in zip(row, v)) for row in M)


def sym(k, a, b, c):
    return ((k, 7, 7), (7, a, b), (7, b, c))


def matsym(G):
    a, b, c, d, e, f = G
    return ((a, b, c), (b, d, e), (c, e, f))


def minors(V):
    D3 = gcd(*(a*(e*i-f*h) + b*(f*g-i*d) + c*(d*h-e*g)
               for (a, b, c), (d, e, f), (g, h, i) in combinations(V, 3)))
    D2 = gcd(*(x*y1-y*x1 for u, v in combinations(V, 2)
               for (x, y), (x1, y1) in combinations(zip(u, v), 2)))
    D1 = gcd(*(x for v in V for x in v))
    return D1, D2, D3


def eigen_test(M):
    k, a, b, c, x, y, _ = M
    if k == -1:
        v, e = (1, 0, -1), -8
    elif k == 9:
        v, e = (1, 0, 1), 16
    elif k == a == 3:
        v, e = (7, -5, -6), -8
    elif k == a == 5:
        v, e = (7, 5, 6), 16
    else:
        return True
    assert matvec(sym(k, a, b, c), v) == tuple(e*w for w in v)
    return (v[0] + x*v[1] + y*v[2]) % e == 0


if __name__ == "__main__":
    starts = list(heads())
    good = [(M, R) for M, R in starts if eigen_test(M) and (M[4] % 49 or M[5] % 49)]
    n = left = 0
    for M, R in good:
        L = sym(*M[:4])
        for U, G in tails(M, R):
            n += 1
            LG = [matvec(L, col) for col in matsym(G)]
            left += minors(U) == minors(U + LG)
    print(len(starts), len(good), n, left)

