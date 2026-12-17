"""High columns at five when there is no jointly low position."""
from itertools import combinations, combinations_with_replacement, product
from math import gcd

A = [2**a * 3**i * 7**j for a, i, j in product((0, 1, 2), (1, 2), (1, 2))]
B = [2**a * 7**j for a, j in product((1, 2, 3, 4), (1, 2))]
E = [d for d in range(2, 7057) if 7056 % d == 0
     and d not in (2, 3, 4, 6, 7, 8, 9, 16, 18, 49)]


def starts(s):
    for a, i, k, j, u in product((1, 2, 3, 4), (0, 1, 2),
                                  (-1, 1), (0, 1), range(-2, 7)):
        D = 2**a * 3**i * 5
        if D == 10:
            continue
        if s == 1 and (i == 0 or a == 1):
            continue
        if s == 2 and (u < -1 or u > 5 or u == 0):
            continue
        if (k - (u if s == 1 else 20-3*u)*D//5) % 5 or (u + 5*D*j*k) % 7:
            continue
        yield D, a, i, k, j, u


def signed(L):
    return [d if d % 5 == 1 else -d for d in L if d % 5 in (1, 4)]


def singleton(D, a, i, k):
    for m, n in [(2, 1), (2, 2), (3, 1)]:
        for X, Y, Z in product(combinations_with_replacement(signed(A), m),
                               combinations_with_replacement(signed([d for d in B if d % 4 == 0]), n),
                               combinations_with_replacement(signed(E), 4-m-n)):
            if (1 + sum(X)) % 2**a or (1 + sum(Y)) % 3**i:
                continue
            if (1 + sum(X+Y+Z) + k*D) % (5*D):
                continue
            yield X, Y, Z


def pair(D, a, i, k):
    # t is the multiplicity on A, and the two signs are those of the sum column.
    for x, y, t, h, w in product(A, B, (1, 2), (-1, 1), (-1, 1)):
        if gcd(D, x) == 1:
            continue
        if (2*x - h*(3-t)) % 5 or (2*y - w*t) % 5:
            continue
        if (2+2*x*h) % 2**a or (2+2*y*w) % 3**i:
            continue
        if (2+2*x*h+2*y*w+2*k*D) % (5*D):
            continue
        yield x, y, t, h, w


if __name__ == "__main__":
    for s in (1, 2):
        print("size", s)
        for D, a, i, k, j, u in starts(s):
            cases = list((singleton if s == 1 else pair)(D, a, i, k))
            print((D, k, j, u), len(cases))
            for case in cases:
                if s == 2:
                    print(case)
                    continue
                X, Y, Z = case
                assert Y == (-784,)
                V = [d for d in X+Z if d % 49]
                assert all(d % 7 == 0 for d in V)
                for n in range(len(V)+1):
                    for Q in combinations(V, n):
                        if (896+sum(Q)) % 49 == 0:
                            print(case, Q)

