"""Enumerate the active high systems for active.cpp.  Output is deterministic."""
from itertools import permutations
from math import isqrt


def profiles(p):
    # Here s denotes the denominator lambda of the active mean.
    for s in ((2,) if p == 5 else (1, 2, 3)):
        def extend(mass, pairs):
            if mass == 0:
                if len(pairs) >= 2 and (k > 1 or len(pairs) >= 3):
                    yield pairs
                return
            for n in range(1, p):
                if (p-1) % n:
                    continue
                for t in range(1, isqrt(mass // n)+1):
                    if t*n % s or (len(pairs) > 1 and (n, t) < pairs[-1]):
                        continue
                    yield from extend(mass-n*t*t, pairs + [(n, t)])
        for k in range(1, isqrt(p // s)+1):
            for pairs in extend(p*s-(k*s)**2, [(1, k*s)]):
                n, t = zip(*pairs)
                yield s, n, t


def matrices(p, s, n, t):
    size = len(n)
    center, radius = (p-1)//2, (p+1)//2
    F = [[0] * size for _ in n]

    def signature(i, j):
        return n[j], t[j], tuple(row[j] for row in F[:i])

    def extend(i):
        if i == size:
            yield tuple(tuple(row) for row in F)
            return
        cost = n[i]*t[i]**2//s + sum(F[i][j] * F[j][i] for j in range(i))
        if cost > radius**2:
            return
        target = -center*t[i] - sum(F[i][j] * t[j] for j in range(i))
        order = [j >= i+2 and signature(i, j-1) == signature(i, j) for j in range(size)]

        # h, b are the remaining weighted sum and squared norm in F-center*I.
        def fill(j, h, b):
            if j == size:
                if not h and not b and all(
                        sum(F[k][l] * F[l][i] for l in range(size))
                        == (p-1)*F[k][i] - t[i]*t[k]*n[i]//s for k in range(i)):
                    yield from extend(i + 1)
                return
            if h*h*n[i] > b * sum(t[k]**2 * n[k] for k in range(j, size)):
                return
            if j == i:
                for x in range(p+1):
                    if (x-center)**2 > b:
                        continue
                    F[i][j] = x
                    yield from fill(j+1, h-(x-center)*t[j], b-(x-center)**2)
                F[i][j] = 0
                return
            g = isqrt(b*n[j] // n[i])
            lo = max(-g, F[i][j-1]) if order[j] else -g
            for x in range(lo, g+1):
                if x*n[i] % n[j]:
                    continue
                y = x*n[i] // n[j]
                F[i][j], F[j][i] = x, y
                yield from fill(j+1, h-x*t[j], b-x*y)
            F[i][j] = F[j][i] = 0

        yield from fill(i, target, radius**2-cost)

    def canonical(F):
        cls = [(n[i], t[i], F[0][i]) for i in range(size)]
        return min(tuple(tuple(F[i][j] for j in perm) for i in perm)
                   for perm in permutations(range(size)) if perm[0] == 0
                   and all(cls[i] == cls[j] for i, j in enumerate(perm)))

    return sorted({canonical(F) for F in extend(0)})


for p in (5, 7):
    for s, n, t in profiles(p):
        for F in matrices(p, s, n, t):
            print(p, s, len(n), *n, *t, *(x for row in F for x in row))
