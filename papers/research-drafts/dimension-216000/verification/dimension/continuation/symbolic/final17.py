"""Exact orbit search for cube-mid:seventeen. No input files or dependencies."""
from collections import Counter
from functools import lru_cache
from itertools import product

L = 216000
P = 17


def least(x):
    return (x + 8) % P - 8


def atoms():
    for a, b, c in product(range(7), range(4), range(4)):
        if (a > 0) + (b > 0) + (c > 0) < 2:
            continue
        if (not b or not c) and a < 4:
            continue
        if not a and b < 2:
            continue
        d = 2**a * 3**b * 5**c
        if d == L:
            continue
        l = least(8 * d)
        mark = (a == 0) + 2 * (b == 0) + 4 * (c == 0)
        for m in (1, 2, 4, 8, 16, 17, 34, 68):
            s = m * l * l
            if s > 76 or 132 * least(m * d)**2 > 289 * m:
                continue
            yield s, mark, d, l, m, m * d * l


rows = sorted(atoms())
print('orbit types', len(rows))
mins = {i: min(s for s, j, *_ in rows if i == j) for i in (0, 1, 2, 4)}
print('minimum square costs by omitted prime bit', mins)
needed = [sum(mins[i] for i in (1, 2, 4) if i & mask) for mask in range(8)]


@lru_cache(maxsize=None)
def exact(j, S, D, mask):
    """Unordered multisets with remaining square sum S and degree sum D."""
    if S == 0:
        return ((),) if D == mask == 0 else ()
    if S < needed[mask] or 16*abs(D) > S*L:
        return ()
    good = []
    for k in range(j, len(rows)):
        s, mark, d, l, m, w = rows[k]
        if s > S:
            break
        if S-s == 0 and D != w:
            continue
        if S-s != 0 and S-s < mins[0]:
            continue
        left = mask & ~mark
        if S-s < needed[left] or 16*abs(D-w) > (S-s)*L:
            continue
        good.extend((k, *tail) for tail in exact(k, S-s, D-w, left))
    return tuple(good)


def five_sums(config):
    values = {0}
    for k in config:
        s, mark, d, l, m, w = rows[k]
        if d % 25:
            values |= {(v+w) % 125 for v in values}
    return tuple(sorted(values))


for F in (-9, 8):
    counts = []
    five = Counter()
    for S in range(68, 77):
        configs = exact(0, S, (S-72)*L-F, 7)
        counts.append(len(configs))
        for cfg in configs:
            five[five_sums(cfg)] += 1
    print('F', F, 'joint counts for S=68..76', counts)
    for values, n in sorted(five.items()):
        print('  possible fifth degree sums', values, 'for', n, 'configurations')
        assert (-F) % 125 not in values
    exact.cache_clear()
