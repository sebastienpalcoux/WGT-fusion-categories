"""Complete the Gram matrix and test neutral degrees at the central orbits."""
from collections import Counter
from itertools import product
import sys


def sign(d):
    return d if d % 3 == 1 else -d


def part(d, p):
    return p*p if d % (p*p) == 0 else p if d % p == 0 else 1


DEGREES = tuple(sign(2**a * 5**b * 7**c)
                for a, b, c in product(range(4), range(3), range(3))
                if sum(v > 0 for v in (a,b,c)) >= 2
                and 2**a * 5**b * 7**c not in (10, 14, 50, 98))
I3 = {x for x in DEGREES if x % 35 == 0 and x % 8}


def positions(c, d, split):
    # Transport from each P_p. Complementary labels don't contribute on T.
    t5 = c[0] + sum(c[i]*d[i] for i in range(1, split))
    t7 = c[0] + sum(c[i]*d[i] for i in range(split, len(d)))
    return tuple(x for x in DEGREES
                 if not (c[0] % 2 and x % 4 == 0)
                 and t5 % part(x, 5) == 0 and t7 % part(x, 7) == 0)


def grams(goal, diagonal, rows, first=0, used=()):
    # Enumerate all multisets of exterior rows. Every row costs at least
    # one at (0,0). Comparing diagonal entries suffices for pruning.
    if goal[0] == 0:
        if not any(goal):
            yield used
        return
    for r in range(first, len(rows)):
        m, c, x, term = rows[r]
        if any(term[i] > goal[i] for i in diagonal):
            continue
        target = tuple(a-b for a, b in zip(goal, term))
        yield from grams(target, diagonal, rows, r, used + ((m, c, x),))

def check(line, stats):
    key, split, n, *data = map(int, line.split())
    stats['Central matrices'] += 1
    d, h, M = zip(*(data[i:i+3] for i in range(0, 3*n, 3)))
    start = 3*n
    stop = start + n*n
    A = [data[i:i+n] for i in range(start, stop, n)]
    assert M[0] == d[0] == 1 and all(z % 3 == 1 for z in d)
    assert len(data) >= stop and (len(data)-stop) % (n+1) == 0
    assert all(A[i][0] == h[i] for i in range(n))
    assert all(M[i]*A[i][j] == M[j]*A[j][i]
               for i in range(n) for j in range(n))

    pairs = [(i,j) for i in range(n) for j in range(i+1)]
    diagonal = [k for k, (i,j) in enumerate(pairs) if i == j]
    goal = tuple(M[i]*(27*(i==j)+6*A[i][j]
                       -sum(A[i][k]*A[k][j] for k in range(n)))
                 for i, j in pairs)
    assert goal[0] > 0
    rows = []
    for r in range(stop, len(data), n+1):
        m, *c = data[r:r+n+1]
        stats['Exterior row choices'] += 1
        x = positions(c, d, split)
        if x:
            rows.append((m, c, x, tuple(m*c[i]*c[j] for i, j in pairs)))

    base = 3 + sum(x*y*m for x, y, m in zip(d, h, M))
    central = [M[i]*sum(a*x for a, x in zip(row, d))
               for i, row in enumerate(A)]
    for fit in grams(goal, diagonal, rows):
        stats['Exact Gram decompositions'] += 1
        mod = 560 if all(c[0] % 2 == 0 for m, c, x in fit) else 280
        for degrees in product(*(x for m, c, x in fit)):
            stats['Degree tuples'] += 1
            if not any(y in I3 for y in degrees):
                continue
            stats['Allowing I3'] += 1
            total = base + sum(m*c[0]*y for (m,c,x), y in zip(fit,degrees))
            if total % mod or total % 27 != 9:
                continue
            stats['After degree pairing'] += 1
            for i in range(n):
                num = central[i] + sum(m*c[i]*y
                                        for (m,c,x), y in zip(fit,degrees))
                if num % (M[i]*d[i]):
                    print('Last rejection', key, d, degrees, total, i,
                          num, 'mod', abs(M[i]*d[i]))
                    break
            else:
                stats['Survivors'] += 1
                print('Survivor', key, d, A, fit, degrees)


if __name__ == '__main__':
    stats = Counter()
    for line in sys.stdin:
        check(line, stats)
    stats['Survivors'] += 0
    for tag, count in stats.items():
        print(tag, count)
    assert stats['Central matrices'] > 0 and stats['Survivors'] == 0
