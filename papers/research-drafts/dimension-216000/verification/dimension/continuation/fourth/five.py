"""Exact reciprocal-slope test at p=5.  Arguments are descent and active matrix files."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import ceil, floor, gcd
import sys

if not __debug__:
    raise RuntimeError("Run without -O so all checks are enabled")


def matrices(filename, high, prime=5, allowed=None):
    # Divide the high row by p so its right side is r, not p*r.
    with open(filename) as inp:
        for line in inp:
            p, s, size, *data = map(int, line.split())
            if p != prime or (allowed is not None and s not in allowed):
                continue
            n, t, F = data[:size], data[size:2*size], data[2*size:]
            assert len(F) == size**2 and all(a*b % s == 0 for a, b in zip(n, t))
            w = [a*b//s for a, b in zip(n, t)]
            C = [[p*F[i*size+j] - t[i]*w[j] for j in range(size)] for i in range(size)]
            if high:
                for i in range(size):
                    C[i].append(p*t[i])
                C.append(w + [0])
            yield C


def inverse_at(M, slopes):
    """Sign and inverse of M minus the diagonal slopes in proper low rows."""
    size = len(M)
    A = [list(map(Q, row)) + [Q(i == j) for j in range(size)] for i, row in enumerate(M)]
    for i, h in enumerate(slopes, 1):
        A[i][i] -= Q(1, h)
    sign = 1
    for i in range(size):
        k = next((k for k in range(i, size) if A[k][i]), None)
        if k is None:
            return 0, None
        if k != i:
            A[k], A[i] = A[i], A[k]
            sign = -sign
        x = A[i][i]
        if x < 0:
            sign = -sign
        A[i] = [v/x for v in A[i]]
        for j in range(size):
            if j != i and A[j][i]:
                x = A[j][i]
                A[j] = [a-x*b for a, b in zip(A[j], A[i])]
    return sign, [row[size:] for row in A]


def high_coefficients(C, K):
    """Bound c=z_H/r at slopes +/-1 and 1/r=+/-1/6."""
    D = K + [len(C)-1]
    M = [[C[i][j] for j in D] for i in D]
    signs, values = set(), []
    for h in product((-1, 1), repeat=len(K)-1):
        sign, J = inverse_at(M, h)
        assert sign
        signs.add(sign)
        for denom in (-6, 6):
            values.append(J[-1][-1] + J[-1][0]/denom)
    assert len(signs) == 1
    return range(ceil(min(values)), floor(max(values))+1)


def check(C, K, c, stats):
    high = c is not None
    size = len(C) - high
    # Eliminate r using the last row and put z_H=c*r.
    B = [[C[i][j] + (c*C[i][-1]*C[-1][j] if high else 0)
          for j in K] for i in range(size)]
    M = [B[i] for i in K]
    if high:
        B.append([C[-1][j] for j in K])

    @lru_cache(None)
    def vertex(h):
        sign, J = inverse_at(M, h)
        if not sign:
            return sign, ()
        z = [row[0] for row in J]
        d = [sum(a*b for a, b in zip(row, z)) for row in B]
        assert d[0] == 1 and all(z[i] == h[i-1]*d[K[i]] for i in range(1, len(K)))
        return sign, tuple(d[1:] + [z[0]])

    def explore(cell):
        # (±h,) fixes z_i/d_i. (-b,b) is a box for |z_i/d_i| >= b.
        corners = [vertex(h) for h in product(*cell)]
        signs = {sign for sign, values in corners}
        if len(signs) == 1 and 0 not in signs:
            bounds = [(min(col), max(col)) for col in zip(*(v for sign, v in corners))]
            if any(max(abs(l), abs(u)) < 6 for l, u in bounds[:-1]):
                stats['size'] += 1
                return
            if any(ceil(l) > floor(u) for l, u in bounds):
                stats['integer'] += 1
                return
        if len(corners) == 1:
            sign, values = corners[0]
            assert sign
            *proper, z0 = map(int, values)
            if any(gcd(a, b) == 1 for a, b in combinations(proper, 2)):
                stats['gcd'] += 1
                return
            # Verify every exceptional tuple using the complementary prime 83.
            stats['exception'] += 1
            d = [1] + proper
            z = [z0] + [0]*(len(C)-1)
            for j in range(1, len(K)):
                z[K[j]] = cell[j-1][0]*d[K[j]]
            if high:
                z[-1] = c*d[-1]
                d[-1] *= 5
            print('d', *d)
            print('z', *z)
            assert all((z[i]-z0*d[i]) % 83 for i in range(1, len(C)) if d[i] % 83)
            assert any(d[i] % 83 == 0 and C[i][0] % 83 for i in range(1, size))
            return
        stats['split'] += 1
        b, j = min((x[1], i) for i, x in enumerate(cell) if len(x) == 2)
        stats['largest split'] = max(stats['largest split'], b)
        for x in [(-b,), (b,), (-b-1, b+1)]:
            explore(cell[:j]+[x]+cell[j+1:])

    explore([(-1, 1)]*(len(K)-1))


if __name__ == "__main__":
    for filename, high in zip(sys.argv[1:], (True, False)):
        stats = Counter()
        for C in matrices(filename, high):
            stats['matrices'] += 1
            for mask in range(1, 1 << (len(C)-high), 2):
                K = [i for i in range(len(C)-high) if mask >> i & 1]
                stats['supports'] += 1
                for c in high_coefficients(C, K) if high else [None]:
                    stats['systems'] += 1
                    check(C, K, c, stats)
        print('neutral' if high else 'active', sorted(stats.items()))
