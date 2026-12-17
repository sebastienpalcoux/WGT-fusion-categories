"""Read the complete output of degree18/gram8.cpp on standard input.
Verify the fifth-place restrictions at dyadic valuation eight.
All entries refer to the signed coordinates used by the Gram generator.
"""
from itertools import product
import sys


def rows(source):
    for i, line in enumerate(source, 1):
        n, p, a, odd, even = map(int, line.split())
        marks = [tuple(map(int, next(source).split())) for _ in range(n)]
        rest = [tuple(map(int, next(source).split())) for _ in range(odd+even)]
        assert all(len(m) == n+4 and abs(m[2]) in (1, 2) for m in marks)
        assert all(len(r) == n+2 and r[1] % 8 for r in rest)
        yield i, p, a, marks, rest


def kernel5(A):
    """Enumerate the full right nullspace over F5."""
    n = len(A[0])
    M = [[x % 5 for x in row] for row in A]
    pivots = []
    for j in range(n):
        s = len(pivots)
        u = next((k for k in range(s, len(M)) if M[k][j]), None)
        if u is None:
            continue
        inv = pow(M[u][j], -1, 5)
        v = [x*inv % 5 for x in M[u]]
        M[u], M[s] = M[s], v
        for k, row in enumerate(M):
            if k != s and row[j]:
                M[k] = [(x-row[j]*y) % 5 for x, y in zip(row, v)]
        pivots.append(j)
    free = sorted(set(range(n))-set(pivots))
    for b in product(range(5), repeat=len(free)):
        z = [0]*n
        for j, x in zip(free, b):
            z[j] = x
        for row, j in zip(M, pivots):
            z[j] = -sum(row[t]*z[t] for t in free) % 5
        yield z


def dot(r, z):
    return sum(x*y for x, y in zip(r, z)) % 5


def main():
    assert __debug__
    both = only36 = vectors = 0
    for i, p, a, marks, rest in rows(iter(sys.stdin)):
        H = [[a]+[4*m[0]*m[1] for m in marks]]
        H += [[4*m[1]]+[8*t for t in m[4:]] for m in marks]
        R = [[r[1]]+[4*t for t in r[2:]] for r in rest]
        h = [abs(r[1]) & -abs(r[1]) for r in rest]
        X = [1]+[4*m[2] for m in marks]
        assert dot(H[0], X) == p % 5
        assert all(not dot(r, X) for r in R)
        scalar = all((dot(r, X)-p*x) % 5 == 0 for r, x in zip(H, X))
        no108 = all(abs(m[2]) == 1 for m in marks)
        if no108:
            only36 += 1
            assert scalar
            # Here w=K d_active has H w=0. A five-free residual needs h=4.
            A = H+[r for t, r in zip(h, R) if t != 4]
            for w in kernel5(A):
                vectors += 1
                assert not any(w), (i, w)
        # Test the support of d_U on the marks, allowing all subsets.
        for sub in product(*[(0, x) for x in X[1:]]):
            z = [1, *sub]
            if no108 and all(not dot(r, z) for r in R):
                assert z == X, (i, z)
            # Whenever a 108 occurs anywhere in P, K d_U is proportional to d.
            s = dot(H[0], z)
            if not s or any((dot(r, z)-s*x) % 5 for r, x in zip(H[1:], X[1:])):
                continue
            if any(t != 4 and dot(r, z) for t, r in zip(h, R)):
                continue
            assert z == X and scalar, (i, z)
            both += 1
    print("Complete Gram profiles", i)
    print("Without a marked 108", only36)
    print("Kernel vectors tested", vectors)
    print("Proportional assignments", both)
    assert (i, only36, vectors, both) == (17673, 4219, 4219, 14469)
    print("Only the full marked set survives and all residuals are five-divisible.")


if __name__ == '__main__':
    main()
