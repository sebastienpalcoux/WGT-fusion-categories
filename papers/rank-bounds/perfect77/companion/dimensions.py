"""Recover the 12 nontrivial multisets of simple dimensions in Perfect.tex.

Run in the directory with census.py. The input consists of the ordinary
character degrees, centralizer orders and multiplier cases in the proof.
The routine for a twisted double works flux class by flux class.
"""

import csv
from collections import Counter
from pathlib import Path

from census import classes


def square_sum(degrees):
    return sum(x*x for x in degrees)


def double(group, *sectors):
    """The first argument lists ordinary degrees of the ambient group.

    A sector is a pair (number of classes, degrees of the centralizer).
    An integer h in place of the degree list abbreviates h linear characters.
    """
    order = square_sum(group)
    degrees = list(group)
    for copies, irred in sectors:
        if isinstance(irred, int):
            irred = [1]*irred
        size, residue = divmod(order, square_sum(irred))
        if residue:
            raise ValueError("Centralizer order does not divide the group order")
        degrees.extend([size*a for a in irred] * copies)
    if square_sum(degrees) != order**2:
        raise ValueError("Inconsistent class sizes")
    return Counter(degrees)


def semion_centralizer(group, *cyclic):
    """Remove a semion factor from the twisted double of a binary group."""
    degrees = double(group, (1, group), *((1, m) for m in cyclic))
    if any(n % 2 for n in degrees.values()):
        raise ValueError("Odd multiplicity in a semion product")
    return Counter({d: n//2 for d, n in degrees.items()})


def gauging(semion):
    """A5 permutation gauging, with either semion sign if semion is True."""
    neutral = [1, 3, 3, 4, 5] + [10, 10, 20] + [5, 5, 5, 15]
    if semion:
        neutral += [2, 2, 4, 6] + [10, 10, 20] + [10]*3
    involution = [60]*8 if semion else [30]*8 + [60]*2
    other = ([40]*12 + [48]*10) * (2 if semion else 1)
    return Counter(neutral + involution + other)


def types():
    D8 = [1]*4 + [2]
    D12 = [1]*4 + [2]*2
    H = [1]*4 + [2]*5
    L8 = [1] + [7]*4 + [8] + [9]*3
    yield double([1, 3, 3, 4, 5], (1, 4), (1, 3), (2, 5))
    yield double([1, 3, 3, 6, 7, 8], (1, D8), (1, 3), (1, 4), (2, 7))
    yield semion_centralizer([1, 2, 2, 3, 3, 4, 4, 5, 6], 4, 6, 6, 10, 10, 10, 10)
    yield double([1, 5, 5, 8, 8, 9, 10], (1, D8), (2, 9), (1, 4), (2, 5))
    yield gauging(False)
    yield semion_centralizer([1, 3, 3, 4, 4, 6, 6, 6, 7, 8, 8],
                              6, 6, 8, 8, 8, 14, 14, 14, 14)
    yield double([1, 5, 5, 10, 10, 11, 12, 12], (1, D12), (2, 5), (2, 6), (2, 11))
    yield double(L8, (1, [2, 2]), (3, 7), (4, 9))
    yield gauging(True)
    yield double(L8, (1, 8), (3, 7), (4, 9))
    yield double([1, 7, 7, 12, 12, 12, 13, 14, 14], (1, D12), (2, 6), (3, 7), (2, 13))
    yield double([1, 6, 10, 10, 14, 14, 15, 21, 35],
                 (1, H), (1, [1]*9 + [3]*3), (1, 9), (1, 4), (1, 5), (1, 12), (2, 7))


def main():
    counts = Counter((r, d) for r, d, *_ in classes())
    found = {(1, 1): Counter({1: 1})}
    for t in types():
        key = sum(t.values()), square_sum(t.elements())
        if key in found or t[1] != 1 or any(key[1] % (x*x) for x in t):
            raise ValueError("Invalid dimension multiset")
        found[key] = t
    if len(found) != 13 or set(found) != set(counts):
        raise ValueError("Discrepancy between dimension multisets and census")
    with Path("types.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("rank", "dimension", "simple_dimension", "multiplicity"))
        print("Rank, dimension, classes and degrees. Brackets indicate multiplicity.")
        for key in sorted(found):
            entries = sorted(found[key].items())
            print(*key, counts[key], "|", " ".join(
                str(x) + (f"[{m}]" if m != 1 else "") for x, m in entries))
            for x, mult in entries:
                writer.writerow(key + (x, mult))


if __name__ == "__main__":
    main()
