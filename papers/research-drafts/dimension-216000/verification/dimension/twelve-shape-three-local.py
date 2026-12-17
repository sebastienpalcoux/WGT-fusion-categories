
"""Neutral color separation at the compulsory ternary blocks."""
from pathlib import Path
from runpy import run_path
from collections import Counter
from itertools import product


hom = run_path(str(Path(__file__).with_name("twelve-hom.py")))
profiles, mv = hom["profiles"], hom["mv"]
counter = Counter()
for j, (m, M, a, U, V, f) in enumerate(profiles(), 1):
    c = mv(M, a)
    for e in range(1, 5):
        if not all(x%5 in (0, e*y % 5) for x, y in zip(c, a)):
            continue
        marked = [k for k, x in enumerate(c) if x%5]
        if not any(a[k] == 4 for k in marked):
            continue
        for selected in product([False, True], repeat=len(marked)):
            A = {k for k, bit in zip(marked, selected) if bit}
            r = mv(M, tuple(y if k in A else 0 for k, y in enumerate(a)))
            if any(x%5 and not y%5 for x, y in zip(r, a)):
                continue
            if any((3*e*r[k] - 2*a[k]*(k in A)) % 5 for k in marked):
                continue
            counter[e, 0 if not A else 1 if len(A) == len(marked) else 2] += 1
            assert not A or len(A) == len(marked)
assert j == 363
assert [counter[e, k] for k in (0, 1) for e in range(1, 5)] == [50, 80, 74, 54]*2
print(sorted(counter.items()))

