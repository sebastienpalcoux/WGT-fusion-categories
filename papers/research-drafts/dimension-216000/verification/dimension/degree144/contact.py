"""Join the neutral contacts and test the remaining ternary partners."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from larger import homog, subsets


def join():
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    counts = Counter()
    with open('contact.out') as stream:
        for line in stream:
            row = tuple(map(int, line.split()))
            key = row[:7]
            H, s, N, N3 = row[7:11]
            assert (len(row)-11) % 4 == 0
            view = tuple(sorted(row[i:i+4] for i in range(11, len(row), 4)))
            groups[key][H, s][N % 21, N3 % 9].add(view)
            counts[H] += 1
    print('output rows', sorted(counts.items()))
    matches = []
    for key, data in groups.items():
        f, active, m, parity, b, x, twice = key
        C = [()]
        if f == 6:
            C = [(r,) for r in data[252, 2]]
            C.extend(combinations_with_replacement(sorted(data[252, 1]), 2))
        for H in (4, 36):
            for r, views in data[H, 1].items():
                for extra in C:
                    if (x + r[0]+sum(v[0] for v in extra)) % 21:
                        continue
                    if (x + r[1]+sum(v[1] for v in extra)) % 9:
                        continue
                    matches.append((key, H, r, extra))
                    assert H == 4 and m in (2, 4)
                    assert (active, parity, b, x, twice) == (0, 1, 4, 1, 2)
                    assert views == {((3, m//2, -2, 0), (7, m//2, 2, 1))}
                    for v in extra:
                        for R in data[252, 2 if len(extra) == 1 else 1][v]:
                            assert all(h % 9 == 0 for h, _, _, _ in R)
    print('matched residue rows', len(matches))
    for match in sorted(matches):
        print(*match)


def partners():
    result = defaultdict(set)
    for kind, h, weights, B, active, row in homog():
        if not any(abs(x) == 5 for x in h):
            continue
        eligible = [i for i, x in enumerate(h) if x % 8 and (x % 5 == 0 or x % 7 == 0)]
        for R in subsets(eligible):
            if not any(abs(h[i]) == 5 for i in R):
                continue
            v = [sum(line[i]*h[i] for i in R) for line in B]
            if any(a % (x & -x) for x, a in zip(h, v)):
                continue
            if any(v[i]//(h[i] & -h[i]) % 2 == 0 for i in R):
                continue
            if sum(row[i]*h[i] for i in R) % (active & -active):
                continue
            values = tuple(sorted(abs(h[i]) for i in R for _ in range(weights[i])))
            result[kind].add(values)
            assert all(x % 7 for x in values)
    print('partners', sorted((k, sorted(v)) for k, v in result.items()))


if __name__ == '__main__':
    join()
    partners()

