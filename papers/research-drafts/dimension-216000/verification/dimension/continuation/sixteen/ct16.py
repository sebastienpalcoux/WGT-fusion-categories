#!/usr/bin/env python3
"""Two even contacts for neutral degree 216 at ordinary 216000 squared."""

from collections import Counter
from itertools import product, combinations_with_replacement


def contacts(n, height):
    """One signed even orbit of size n.  Store both sums, then witness data."""
    for h, l, j in product((1, 2, 3), (0, 1), (1, 2, 3)):
        b = 2**min(h, height) * 3**l
        d = 2**h * 3**l * 5**j
        for t in range(1 - n*b, n*b):
            if (t - n*b) % 3:
                continue
            for s in (-1, 1):
                yield s*n*d, s*(d//b)*t, d, n, s, t


def groups(height):
    for a in contacts(2, height):
        yield (a,)
    yield from combinations_with_replacement(contacts(1, height), 2)


def run(height):
    odd = [s * 3**a * 5**b for s, a, b in product((-1, 1), (1, 2, 3), (1, 2, 3))]
    count = Counter()
    for g in groups(height):
        R = sum(z[0] for z in g)
        Y = abs(5 + 2*sum(z[1] for z in g))
        if Y not in (75, 375):
            continue
        count['traces'] += 1
        for m, sg in product((2, 3), (-1, 1)):
            w = 5 + 2*R + sg*m*Y
            for L in (odd if m == 2 else [0]):
                choices = {0, L} if abs(L) in (75, 375) else {0}
                for t in choices:
                    if (w + t) % 27:
                        continue
                    count['degree'] += 1
                    for f in (-1, 1):
                        if (w + L - 432*f) % 6912:
                            continue
                        print('survivor', g, Y, m, sg, L, t, f)
                        count['remaining'] += 1
    print('min(t,3)', height, 'traces', count['traces'],
          'degree', count['degree'], 'remaining', count['remaining'])
    if count['remaining']:
        raise RuntimeError('Unresolved configurations')


if __name__ == '__main__':
    for t in (2, 3):
        run(t)
