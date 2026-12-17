#!/usr/bin/env python3
"""Neutral signed degree lists when a low dyadic minimum is available."""
from itertools import product, combinations_with_replacement

def degrees():
    return {d if d % 3 == 1 else -d
            for i in range(7) for j in range(4) if i+j
            for d in [2**i * 5**j]}

def main():
    S = degrees()
    large = set()
    for u, v, w in product(S, repeat=3):
        if 4 not in (u, v, w) or v > w:
            continue
        if 2*(v+w) % u or (u-w) % (3*v) or (u-v) % (3*w):
            continue
        if {u, v, w} <= {-2, 4, -8} or (u == 4 and 4 in (v, w)):
            continue
        large.add((u, v, w))
    print("Rank nine remaining", sorted(large))
    assert large == {(16, 4, 4)}

    possible = set()
    for m in (3, 4):
        for t in combinations_with_replacement(S - {-2, -8}, m-1):
            a = (4,) + t
            if set(a) == {4}:
                continue
            for c in S:
                if sum(a) != (m-3)*c or any((z-c) % (3*z) for z in a):
                    continue
                possible.add((tuple(sorted(a)), c))
    levels = (-8000, -2000, -800, -320, -80, 160, 400, 1600, 4000)
    expected = {(tuple(sorted((-20, 4, 16) + (c,)*j)), c)
                for c in levels for j in (0, 1)}
    print("Rank six remaining", len(possible))
    for u, c in sorted(possible):
        print(u, c)
    assert possible == expected

if __name__ == "__main__":
    main()

