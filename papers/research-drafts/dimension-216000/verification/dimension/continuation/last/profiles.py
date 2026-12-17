"""List the two neutral intersections with the ternary principal block."""
from collections import Counter
from itertools import combinations_with_replacement, product
import sys

DEGREES = {5: (28, 56, 196, 392), 7: (40, 200)}


def stars(l, p):
    # The other nonempty intersection costs at least 4 and I_3 costs 1.
    bound = 36 - (l - 3)**2 - 4 - 1
    types = [(d, y) for d in DEGREES[p] for y in (-4, -2, 2, 4)
             if (y - d*l) % 3 == 0]
    for size in range(1, bound // 4 + 1):
        for rows in combinations_with_replacement(types, size):
            cost = sum(y*y for d, y in rows)
            if cost > bound:
                continue
            if (l + 3 + sum(d*y for d, y in rows)) % p:
                continue
            if size == 1 and cost % (l + 3):
                continue  # kernel containing a vector nonzero at the vacuum
            yield rows, cost


def marked():
    for l in (-1, 1, 5, 7):
        for (s, u), (t, v) in product(stars(l, 5), stars(l, 7)):
            H = 36 - (l - 3)**2 - u - v
            if H >= 1:
                yield l, s, t, H


def partitions(rows):
    # Tame inertia has orbits of size 1 or 2. Signs give D_i = 1 mod 3.
    counts = Counter(rows)
    for pairs in product(*(range(k//2 + 1) for k in counts.values())):
        data = []
        for ((d, y), k), r in zip(counts.items(), pairs):
            e = 1 if d % 3 == 1 else -1
            data.extend([(e*d, e*y, 2)]*r)
            data.extend([(e*d, e*y, 1)]*(k - 2*r))
        yield data


if __name__ == '__main__':
    profiles = list(marked())
    number = 0
    for key, (l, s, t, H) in enumerate(profiles):
        for a, b in product(partitions(s), partitions(t)):
            number += 1
            print(key, l, len(a), len(b), *(x for row in a+b for x in row))
    print('Initial profiles', len(profiles), 'Orbit splittings', number,
          file=sys.stderr)
