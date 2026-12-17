"""The odd orbit in the ternary principal block (du4:small-orbit).
Run with Python 3.10 or newer. Only integers are used.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm


def shapes():
    # The vacuum uses (k-3)^2 >= 4. The odd orbits use at
    # least 8 each, the other orbits at least 4 each.
    for k in (-1, 1, 5, 7):
        for odd in ((8,), (16,), (24,), (8, 8), (8, 16), (8, 8, 8)):
            budget = 36 - (k-3)**2 - sum(odd)
            opts = [(w, a) for a in (1, 2, 4, 5) for w in range(1, 33)
                    if (a % 2 == 0 or w % 8 == 0) and w*a*a <= budget]

            def pick(pos, room, fixed):
                if len(fixed) >= 2:
                    n = (1,) + odd + tuple(w for w, _ in fixed)
                    v = (k,) + (1,)*len(odd) + tuple(a for _, a in fixed)
                    if sum(n) % 3 == 0:
                        yield len(odd), n, v
                for j in range(pos, len(opts)):
                    w, a = opts[j]
                    if w*a*a <= room:
                        yield from pick(j, room-w*a*a, fixed+[opts[j]])

            yield from pick(0, budget, [])


def mul(C, d):
    return tuple(sum(x*y for x, y in zip(row, d)) for row in C)


def matrices(b, n, v):
    # H=C-3I, H D^{-1} H^t <=36 D^{-1}.
    size = len(n)
    k = v[0]
    L = lcm(*n)
    H = [[0]*size for _ in n]
    budget = [36*L//w for w in n]
    for i in range(size):
        H[i][0] = v[i]-3*(i == 0)
        H[0][i] = n[i]*H[i][0]
        budget[i] -= H[i][0]**2*L
    budget[0] -= sum(H[0][j]**2*(L//n[j]) for j in range(1, size))

    def rec(i, j):
        if i == size:
            C = tuple(tuple(r[h]+3*(h == u) for h in range(size)) for u, r in enumerate(H))
            for col in zip(*C):
                y = mul(C, col)
                if mul(C, y) != tuple(6*t+27*x for x, t in zip(col, y)):
                    return
            yield C
            return
        if j == size:
            if sum(H[i][:b+1]) % 2:
                return
            for u in range(i):
                z = sum(H[i][s]*H[u][s]*(L//n[s]) for s in range(size))
                if z*z > budget[i]*budget[u]:
                    return
            yield from rec(i+1, i+1)
            return
        step = n[j]//gcd(n[j], n[i])
        limit = isqrt(budget[i]//(L//n[j]))//step
        for a in range(-limit, limit+1):
            x = a*step
            y = x*n[i]//n[j]
            if (x-k*n[j]*v[i]*v[j]) % 3 or (y-k*n[i]*v[i]*v[j]) % 3:
                continue
            H[i][j] = x
            H[j][i] = y
            ci = x*x*(L//n[j])
            cj = y*y*(L//n[i]) if i != j else 0
            budget[i] -= ci
            budget[j] -= cj
            if budget[j] >= 0:
                yield from rec(i, j+1)
            budget[j] += cj
            budget[i] += ci

    assert min(budget) >= 0
    yield from rec(1, 1)


def degrees(C):
    # Input positions 0, odd, then at most three even orbits.
    both = (35, 175, 245, 1225)
    possible = {'5': (7, 49), '7': (5, 25), '2': both, '-': (5, 25, 7, 49)+both}

    def signed(i, d):
        return d if (C[i][0]-C[0][0]*d) % 3 == 0 else -d

    def powers(i, A, odd_parts):
        t = sum(x*y for x, y in zip(C[i], A))
        assert t % 35 != 0
        two = 2
        while t % two == 0:
            for f in odd_parts:
                yield signed(i, two*f)
            two *= 2

    for types in product('572-', repeat=len(C)-2):
        if '5' not in types or '7' not in types:
            continue
        for f in both:
            A = [1, signed(1, f)] + [0]*len(types)
            w = types.index('2')+2 if '2' in types else None
            for value in (list(powers(w, A, both)) if w else [0]):
                if w:
                    A[w] = value
                domains = [[A[j]] if t == '2' else list(powers(j, A, possible[t]))
                           for j, t in enumerate(types, 2)]
                for v in product(*domains):
                    yield tuple(A[:2])+v


@lru_cache(None)
def invertible(C):
    return all(mul(C, row) == tuple(6*t+27*(i == j) for j, t in enumerate(row))
               for i, row in enumerate(zip(*C)))


def acceptable(C, d):
    if invertible(C):
        for R, x in zip(C, d):
            if (sum(a*b for a, b in zip(R, d))-6*x) % (27*x):
                return False
        return True
    y = mul(C, d)
    return mul(C, y) == tuple(6*t+27*x for t, x in zip(y, d))


def verify():
    tally = Counter()
    for b, n, v in shapes():
        for C in matrices(b, n, v):
            tally[b, n] += 1
            assert b == 1 and n[1] == 8 and len(n) <= 5
            for d in degrees(C):
                assert not acceptable(C, d), (n, C, d)
    print(sorted(tally.items()), sum(tally.values()), 'matrices, no surviving degrees')


if __name__ == '__main__':
    verify()

