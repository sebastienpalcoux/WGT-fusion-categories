"""Exclusion of h=5 mixed dyadic blocks at common degree 24.
Use unmodified degree36/shapelist.py, rank8.py and r16.cpp.
Compile r16.cpp with C++17, run ./r16 1 >rout1, then run this file.
"""
from collections import Counter
from itertools import combinations
from shapelist import records

# Rows X, A, D. Work modulo seven. Inverse of five is three.
H = ((0, -1, -5), (-4, 3, -5), (-12, -3, 3))
assert pow(5, -1, 7) == 3


def partitions(r, B, possible):
    """Find disjoint labelled subsets supporting the three residue vectors."""
    n = len(r)
    unit = [j for j in range(n) if r[j] % 7]
    # On the first subset the row sum with all neutral r is forced.
    opts = [j for j in unit
            if (sum(a*b for a, b in zip(B[j], r))-r[j]*sum(H[0])) % 7 == 0]
    for size in range(1, len(opts)+1):
        for R in combinations(opts, size):
            if possible.isdisjoint(R):
                continue
            # First column determines the other subsets, if possible.
            q = [sum(b[j]*r[j] for j in R) for b in B]
            cols = [set(R), set(), set()]
            for j in unit:
                u = q[j]*pow(r[j], -1, 7) % 7
                if u == H[1][0] % 7:
                    cols[1].add(j)
                if u == H[2][0] % 7:
                    cols[2].add(j)
            if not all(cols) or cols[0] & (cols[1] | cols[2]):
                continue
            vectors = [[x if j in col else 0 for j, x in enumerate(r)]
                       for col in cols]
            if all((sum(B[j][l]*vectors[c][l] for l in range(n))
                    - sum(H[a][c]*vectors[a][j] for a in range(3))) % 7 == 0
                   for c in range(3) for j in range(n)):
                yield cols


def main():
    totals = Counter()
    selected = Counter()
    kept = Counter()
    matches = Counter()
    for kind, n, r, B in records():
        totals[kind] += 1
        r, B = r[:n], B[:n]
        possible = {j for j, x in enumerate(r)
                    if abs(x) in (5, 10, 20, 25, 50, 100)}
        if not possible:
            continue
        selected[kind] += 1
        hits = list(partitions(r, B, possible))
        if not hits:
            continue
        kept[kind] += 1
        matches[kind] += len(hits)
        if kind in (9, 16):
            assert all(x % 3 for x in r)
        else:
            assert kind == 30 and n == 10
            assert [i for i, x in enumerate(r) if x % 3 == 0] == [0]
            assert all(abs(t) == 1 for t in B[0][1:])
            assert {x*t % 3 for x, t in zip(r[1:], B[0][1:])} == {1, 2}
    print('kind  number  selected  kept  partitions')
    for k in sorted(totals):
        print(k, totals[k], selected[k], kept[k], matches[k])
    print('total', *(sum(c.values()) for c in (totals, selected, kept, matches)))
    assert sum(totals.values()) == 53455
    assert kept == {9: 1, 16: 1, 30: 6}
    assert matches == {9: 1, 16: 5, 30: 12}


if __name__ == '__main__':
    main()
