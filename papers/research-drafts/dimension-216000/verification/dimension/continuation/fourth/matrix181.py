"""Exact reciprocal tests for neutral matrix 181."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, floor
from collections import Counter
from five import inverse_at
M = [[21, -14, 14, 14], [-14, 35, 0, 14], [14, 0, 35, 0], [14, 14, 0, 35]]

def inv_at(M, h):
    sign, J = inverse_at([[1] + [0] * 4] + [[0] + r for r in M], h)
    assert sign < 0
    w = [-sum(row[1:]) for row in J[1:]]
    return (1 - 49 * sum(w), 2 * (w[0] - w[2]), 2 * (w[1] + w[2] - w[3]))

def allbounds():
    data = [inv_at(M, h) for h in product((-2, 4), repeat=4)]
    return [(min(a), max(a)) for a in zip(*data)]

def cases():
    (lo, hi), (l, r), (a, b) = allbounds()
    print(lo, hi, l, r, a, b)
    for c in range(ceil((1 - 48 / lo) / 7), floor((1 - 50 / hi) / 7) + 1):
        mu = 7 * c - 1
        for m in range(ceil(l * mu), floor(r * mu) + 1):
            for n in range(ceil(a * mu), floor(b * mu) + 1):
                P = (14 * m + 7 * n - mu, 7 * m + 7 * n - mu, -7 * m - mu, -7 * m - 7 * n - mu)
                A = 7 * m - 14 * n
                B = 2 * mu - 14 * m + 21 * n
                C = 5 * mu + 49 - 7 * (m + n)
                if abs(A) * 97 > 2 * (abs(P[0]) + abs(P[2])):
                    continue
                if abs(B) * 97 > 2 * (abs(P[1]) + abs(P[2]) + abs(P[3])):
                    continue
                if (abs(C) - 1) * 97 > sum(map(abs, P)):
                    continue
                yield (c, m, n, P, Q(A, 2), Q(B, 2), C)

def ok(p, x):
    if not x:
        return False
    h = (p / x + 1) / 49
    return h.denominator == 1 and (h <= -2 or h >= 4)
stats = Counter()

def decompose(P, y):
    assert y
    stats['calls', len(P)] += 1
    if len(P) == 1:
        if ok(P[0], y):
            yield (y,)
        return
    for i, p in enumerate(P):
        u = abs(p * len(P) / y)
        cap = floor((u + 1) / 49)
        stats['cap'] = max(stats['cap'], cap)
        for h in range(-cap, cap + 1):
            if -2 < h < 4:
                continue
            a = Q(p, 49 * h - 1)
            if a == y:
                continue
            for t in decompose(P[:i] + P[i + 1:], y - a):
                yield (t[:i] + (a,) + t[i:])

def proposals(P, A, B):
    a, b, c, d = P
    if A:
        for x, t in decompose((a, -c), A):
            if B + t:
                for u, v in decompose((b, -d), B + t):
                    yield (x, u, -t, -v)
    else:
        for u, x, v in decompose((b, c, -d), B):
            if ok(a, x):
                yield (x, u, x, -v)

def verify():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    stats.clear()
    remaining = []
    for c, m, n, P, A, B, C in cases():
        stats['cases'] += 1
        for X in proposals(P, A, B):
            stats['proposals'] += 1
            y = C - sum(X)
            if not y or abs(y.numerator) != 1:
                continue
            stats['r'] += 1
            remaining.append(int(1 / y))
    print('triples', stats['cases'], 'tests with repetitions', stats['proposals'], 'integral r', remaining)
    assert stats['cases'] == 476 and stats['proposals'] == 39 and (remaining == [-1, -1])
if __name__ == '__main__':
    verify()
