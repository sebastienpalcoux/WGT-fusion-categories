"""Orbit and denominator tables for the A5 arguments in Perfect.tex.

Use Python 3.10 or later with the standard library. A sign after an orbit
length is its commutator sign. A bare length has no sign to choose.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt
from typing import NamedTuple


def check(actual, expected):
    if actual != expected:
        raise ValueError((actual, expected))


def denominators(n, residual=Fraction(1), start=1):
    """Nondecreasing positive b_1,...,b_n with sum 1/b_i^2 = residual."""
    if n == 0:
        if residual == 0:
            yield ()
        return
    if residual <= 0:
        return
    a, d = residual.numerator, residual.denominator
    lo = max(start, isqrt((d - 1) // a) + 1)
    hi = isqrt(n * d // a)
    for b in range(lo, hi + 1):
        for tail in denominators(n - 1, residual - Fraction(1, b*b), b):
            yield (b,) + tail


# Each row gives the length, the three fixed counts and the signed trace.
# The additional rank cost w-1 is calculated from the neutral lift formula.
ORBIT_TYPES = (
    (30, 2, 0, 0, 0), (20, 0, 2, 0, 0),
    (15, 3, 0, 0, -3), (15, 3, 0, 0, 3),
    (12, 0, 0, 2, 0), (10, 2, 1, 0, 0), (6, 2, 0, 1, 0),
    (5, 1, 2, 0, -1), (5, 1, 2, 0, 1),
    (1, 1, 1, 1, -1), (1, 1, 1, 1, 1),
)


class Profile(NamedTuple):
    n2: int
    n3: int
    n5: int
    m: int
    upper: int
    lengths: tuple
    signs: tuple

    @property
    def free(self):
        return self.upper - len(self.lengths)

    @property
    def signed(self):
        suffix = {-1: "-", 0: "", 1: "+"}
        return " ".join(str(L) + suffix[z] for L, z in zip(self.lengths, self.signs))

    def possible_mod_four(self):
        # An odd-degree sublist contributes 3 mod 4, in addition to the unit.
        residues = {0}
        for L in self.lengths:
            residues |= {(x + L) % 4 for x in residues}
        return 3 in residues


def profiles(col=0, budget=58, n2=1, n3=1, n5=1, m=1, lengths=(), signs=()):
    """Start with 77-19 and subtract w-1. At the end subtract 3m."""
    if col == len(ORBIT_TYPES):
        upper = budget - 3*m
        if upper >= len(lengths) and 0 <= m <= n2 and (n2-m) % 2 == 0:
            b = 1 + sum(lengths) + 60 * (upper - len(lengths))
            check(b + 105*n2 + 260*n3 + 744*n5 + 210*m, 60*77)
            yield Profile(n2, n3, n5, m, upper, lengths, signs)
        return
    L, x, y, z, trace = ORBIT_TYPES[col]
    h, rem = divmod(L + 45*x + 80*y + 144*z + 30*trace, 60)
    check(rem, 0)
    cost = h + x + 3*y + 10*z - 1
    sign = (trace > 0) - (trace < 0)
    for j in range(budget // cost + 1):
        yield from profiles(col + 1, budget - j*cost,
                            n2 + j*x, n3 + j*y, n5 + j*z, m + j*trace,
                            lengths + (L,)*j, signs + (sign,)*j)


def nonsquare(P):
    for row in P:
        q = row.n5
        if q not in (2, 3):
            continue
        if any(n < q+5 and n not in (q, q+3) for n in (row.n2, row.n3)):
            continue
        if q == 2 and row.n3 == 5:
            continue
        floor = 17 if q == 3 else (35 if row.n3 == 2 else 19)
        if row.upper >= floor:
            yield row


def square(P):
    for row in P:
        if row.n5 == 1 and row.n2 >= 4 and row.n2 != 5:
            check(2*row.upper, 128 - 8*row.n3 - 3*row.n2 - 7*row.m)
            yield row


def no_three(P):
    for row in square(P):
        if row.n2 % 3 == 1 and row.n3 in (1, 4, 7) and row.upper >= 19:
            if row.possible_mod_four():
                yield row


def eight(P):
    for row in square(P):
        if row.n3 != 8 or row.upper < 11:
            continue
        counts = Counter(row.lengths)
        d = counts[10]
        if d < 3 or counts[15] + counts[5] == 0:
            continue
        if d == 3 and counts[15] == 0:
            continue
        yield row


def ten_and_eleven(P):
    for row in square(P):
        if row.n3 in (10, 11) and row.upper >= 11 and row.n2 != 6:
            yield row


def check_lists():
    print("Denominators with reciprocal square sum 1")
    full = {n: list(denominators(n)) for n in range(1, 10)}
    check(list(map(len, full.values())), [1, 0, 0, 1, 0, 1, 1, 4, 7])
    for n, rows in full.items():
        for row in rows:
            suffix = ["excluded by 5"] if any(x % 5 == 0 for x in row) else []
            print(n, row, *suffix)
    no_three_sizes = {n for n in full for a in full[n] if all(x % 3 for x in a)}
    check(no_three_sizes, {1, 4, 7})
    print("Denominators with reciprocal square sum 1/2")
    half = {n: list(denominators(n, Fraction(1, 2))) for n in range(2, 7)}
    check(list(map(len, half.values())), [1, 0, 1, 1, 4])
    for n, rows in half.items():
        for row in rows:
            print(n, row)
    print("Nine at order three, with all grade denominators three")
    print("n2 m_max k_min")
    bounds = []
    for n in range(4, 12):
        if n == 5:
            continue
        possible = [m for m in range(n+1) if (m-n) % 2 == 0 and 3*n+7*m <= 34]
        if not possible:
            continue
        m_max = max(possible)
        candidates = full[n] if m_max else [r+r for r in half[n//2]]
        k = min(row.count(2) for row in candidates
                if any(x % 2 == 0 for x in row) and all(x % 5 for x in row))
        bounds.append((n, m_max, k))
        print(n, m_max, k)
    check(bounds, [(4, 2, 4), (6, 2, 3), (7, 1, 3),
                   (8, 0, 2), (9, 1, 2), (10, 0, 2)])


def show(title, rows, count):
    print("\n" + title)
    print("n2 n3 n5 m t_max free_max | signed lengths")
    check(len(rows), count)
    for row in sorted(rows):
        print(*row[:5], row.free, "|", row.signed)


def main():
    check_lists()
    P = list(profiles())
    show("Nonsquare", list(nonsquare(P)), 7)
    show("Eight fixed labels at order three", list(eight(P)), 5)
    show("Ten or eleven fixed labels at order three", list(ten_and_eleven(P)), 8)
    rows = list(no_three(P))
    show("Square dimension prime to fifteen, before the two sign tests", rows, 49)
    bounds = defaultdict(list)
    for row in rows:
        bounds[row.n2, row.n3].append(
            (row.upper, row.lengths.count(30), row.lengths.count(15)))
    print("\nn2 n3 max_t max_30 max_15")
    for key, triples in sorted(bounds.items()):
        print(*key, *map(max, zip(*triples)))
    excluded = [row for row in rows if row.upper > 40]
    check(sorted((r.signed, r.upper) for r in excluded), [("10 5-", 42), ("15- 15+", 46)])
    print("\nLargest bound after the two sign tests", max(
        row.upper for row in rows if row not in excluded))


if __name__ == "__main__":
    main()
