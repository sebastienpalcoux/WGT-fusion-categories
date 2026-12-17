"""Ternary lists at degree 24 and dyadic ratio test. Python 3."""
from collections import defaultdict
from odd24 import forms


def ternary():
    hits = defaultdict(set)
    for kind, r, weight, f, t in forms():
        if -8 not in r or t % 35:
            continue
        assert kind in ("W", "F", "R3", "R4")
        if kind in ("F", "R4"):
            assert r[-1] == t
            r = r[:-1]
        hits[kind, r].add(t)
    r_forms = {(4, 4, -8), (-8, -20, 28), (-8, -8, 16), (-8, -392, 400)}
    assert set(hits) == {(k, r) for k in ("R3", "R4") for r in r_forms} | {
        ("W", (-8, -8)), ("F", (-8, -8))}
    for (kind, r), t_set in sorted(hits.items()):
        if r[-1] == 400:
            assert t_set == {19600}
        print(kind, r, sorted(t_set))


def dyadic():
    values = {1+s*r for r in range(1,3676) if 3675 % r == 0
              for s in (-1, 1)}
    pairs = sorted((x, y) for x in values for y in values
                   if (x-y) % 35 == 0 and x % 35 != 1
                   and (x+2*y) % 18 == 0)
    assert pairs == [(a,a) for a in (-48,-24,-6,0,6)]
    assert len({x % 35 for x,y in pairs}) == len(pairs)
    print("Ratio pairs away from residue one", pairs)


if __name__ == "__main__":
    ternary()
    dyadic()
