
"""Neutral orbit sizes after the two singleton tests at the twelfth multiple."""
from collections import Counter
from pathlib import Path
from runpy import run_path

legacy = run_path(str(Path(__file__).with_name("twelve-hom.py")))
profiles, mv, gauss = (legacy[s] for s in ("profiles", "mv", "gauss"))
size6 = (1, 1, 1, 1, 2)
size9 = (1, 2, 2, 2, 2)
size12 = (2, 2, 2, 2, 2, 2)
first, second, third = Counter(), Counter(), Counter()
for j, (m, M, a, U, V, f) in enumerate(profiles(), 1):
    n = len(m)
    for e in (2, 3):
        if any((x-e*y)%5 for x, y in zip(mv(M, a), a)):
            continue
        first[m] += 1
        A = [tuple(v-e*(i == k) for k, v in enumerate(row))
             for i, row in enumerate(M)]
        A.extend(row for row, t in U+V if t == 1)
        H = [i for i in range(n)
             if a[i] == 4 and any(x[i] for x in gauss(A, n))]
        if not H:
            continue
        second[m] += 1
        if any(y == -2 and t == 1 for y, t in zip(a, m)):
            continue
        third[m] += 1
        if m == size6:
            assert all(i < 4 for i in H)
            assert e == 2 and a[-1] % 8 == 0
            assert M == tuple(tuple(v-3*(i == k) for k,v in enumerate(m))
                              for i in range(5))
            assert U == ((m, 1), (m, 2))
            assert V == tuple((tuple(1-3*(i == k) for k in range(4))
                               + (-1,), 2) for i in range(4)) + (
                                   ((1, 1, 1, 1, -4), 1),)
            assert f[-5:-1] == a[:4] and f[5] == a[4]

assert j == 363
assert first == {(1,)*6:30, size6:48, size9:42, size12:30}
assert second == {size6:27, size9:24, size12:30}
assert third == {size6:15, size9:24, size12:30}
print([sum(s.values()) for s in (first, second, third)])

