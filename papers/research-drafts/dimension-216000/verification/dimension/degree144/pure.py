"""Finite checks for the ordinary neutral dyadic column with degree 4 p."""
from itertools import combinations_with_replacement, product
from math import gcd

m = 11025


def signed(values):
    return [s * x for x in values for s in (-1, 1)]


def degree_rows(p):
    ds = [i for i in range(3, m + 1, 2)
          if m % i == 0 and i % p == 0 and i not in (p, 15, 75)]
    ys = [i for i in range(2, 4 * m + 1, 2)
          if 4 * m % i == 0 and i % p and
          i not in (2, 4, 6, 10, 18, 50, 12, 36, 100, 196)]
    for h, y, a, c in product((-p, p), signed(ys), (0, 2), signed(ds)):
        if gcd(c, y) == 1:
            continue
        z = 1 + c + 2 * y - 4 * (2 - a) * h
        if z % (32 * p):
            continue
        if y % 4 == 0:
            if not any((d + t * c + 8 * h - (2 - b) * y) % (8 * y) == 0
                       and (b != a or d == 1 - a)
                       for d, t, b in product((-1, 1), (-1, 1), (0, 2))):
                continue
        yield h, y, a, c, z // 32


def intersections(p):
    r = 35 // p
    # Four times the remaining squared budget is 4 at five, 6 at seven.
    budget = 4 if p == 5 else 6
    # Split an orbit into singletons for an integral mean and pairs
    # for a strictly half-integral mean.
    choices = []
    for d, z in product((12, 24, 36, 48, 72, 144), (-2, -1, 1, 2)):
        if (2 * d - z) % p == 0:
            choices.append((d, 2 if z % 2 else 1, z))
    for n in range(1, budget // 2 + 1):
        for row in combinations_with_replacement(choices, n):
            if sum(t * z**2 for d, t, z in row) > budget:
                continue
            if (2 + sum(d * t * z for d, t, z in row)) % r == 0:
                yield row


if __name__ == "__main__":
    for p in (5, 7):
        rows = list(degree_rows(p))
        print(p, len(rows), sorted({row[1] for row in rows}))
        print("intersections", list(intersections(p)))
        print("remaining", [row for row in rows if (4 * row[-1] - row[0]) % 35 == 0])
