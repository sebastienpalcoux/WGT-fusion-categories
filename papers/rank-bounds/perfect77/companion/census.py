"""Enumerate the parameter orbits of Theorem 1.1 and write census.csv.

The group cohomology calculations and the choice of torsor origins are in
Perfect.tex. Coordinates use arbitrarily fixed compatible cyclic generators.
No cocycle tables or modular-data matrices are required by this script.
"""

import csv
from collections import Counter
from itertools import product
from pathlib import Path


def orbit_reps(moduli, generators=(), odd=False):
    """One lexicographically minimal residue vector per orbit."""
    seen = set()
    for x in product(*(range(m) for m in moduli)):
        if (odd and x[0] % 2 == 0) or x in seen:
            continue
        orbit = {x}
        stack = [x]
        while stack:
            a = stack.pop()
            for g in generators:
                b = tuple((k * u) % m for k, u, m in zip(g, a, moduli, strict=True))
                if b not in orbit:
                    orbit.add(b)
                    stack.append(b)
        if not (min(orbit) == x and orbit.isdisjoint(seen)):
            raise ValueError("Orbit inconsistency")
        seen.update(orbit)
        yield x, len(orbit)


def fmt(x):
    return "(" + ",".join(map(str, x)) + ")" if x else ""


def family(group, name, rank, dim, moduli, generators=(), odd=False):
    for x, size in orbit_reps(moduli, generators, odd):
        r = rank(x) if callable(rank) else rank
        yield (r, dim, group, name, fmt(moduli), fmt(x), size,
               "no" if name.startswith("Gauging") else "yes")


def classes():
    yield (1, 1, "", "Vec", "", "", 1, "yes")
    double = "Twisted double"
    A5 = ((2, 3, 5), [(1, 1, -1)])
    yield from family("A5", double, 22, 60**2, *A5)
    yield from family("L2(7)", double, 32, 168**2, (12,))
    yield from family("A6", double, 44, 360**2, (4, 3, 5),
                      [(1, -1, 1), (1, 1, -1)])
    yield from family("A7", double, 74, 2520**2, (12,))
    yield from family("L2(8)", double, lambda x: 68 if x[0] else 74, 504**2,
                      (2, 7, 9), [(1, 4, 4)])
    yield from family("L2(11)", double, 58, 660**2, (2, 3, 5))
    yield from family("L2(13)", double, 74, 1092**2, (2, 3, 7))
    yield from family("A5", "Semion centralizer in SL2(5) double", 37, 2*60**2,
                      (120,), [(49,)], odd=True)
    yield from family("L2(7)", "Semion centralizer in SL2(7) double", 57, 2*168**2,
                      (16, 3), odd=True)
    yield from family("A5", "Gauging of P", 44, 16*60**2, *A5)
    for sign in ("+i", "-i"):
        yield from family("A5", "Gauging of P times semion " + sign,
                          74, 32*60**2, *A5)


def main():
    rows = sorted(classes(), key=lambda row: row[:4])
    dist = Counter(row[0] for row in rows)
    expected = {1: 1, 22: 18, 32: 12, 37: 36, 44: 42,
                57: 24, 58: 30, 68: 23, 74: 113}
    if dist != expected or sum(row[-2] for row in rows[1:]) != 486:
        raise ValueError("Unexpected parameters or rank counts")
    families = Counter(row[3].split()[0] for row in rows[1:])
    if families != {"Twisted": 184, "Semion": 60, "Gauging": 54}:
        raise ValueError("Unexpected family counts")
    print("Rank   Classes")
    for rank, count in sorted(dist.items()):
        print(f"{rank:4} {count:9}")
    print("Nontrivial classes", len(rows) - 1)
    print("Group-theoretical among them", sum(row[-1] == "yes" for row in rows[1:]))
    print("All classes including Vec", len(rows))
    with Path("census.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("id", "rank", "dimension", "minimal_group", "construction",
                         "moduli", "representative", "orbit_size", "group_theoretical"))
        for i, row in enumerate(rows):
            writer.writerow((f"P{i:03}", *row))


if __name__ == "__main__":
    main()
