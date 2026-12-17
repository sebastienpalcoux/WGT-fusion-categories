"""Parity check for the homogeneous lists in the positive square case."""
from pathlib import Path
from runpy import run_path
from collections import Counter

hom = run_path(str(Path(__file__).with_name("twelve-hom.py")))
c = Counter()
for j, (m, M, a, U, V, f) in enumerate(hom["profiles"](), 1):
    b = hom["mv"](M, a)
    for e in (2, 3):
        if any(x%5 and (x-e*y)%5 for x,y in zip(b,a)):
            continue
        if not any(y==4 and x%5 for x,y in zip(b,a)):
            continue
        c[e,0] += 1
        if any(y%5 and not x%5 for x,y in zip(b,a)):
            continue
        c[e,1] += 1
        assert all(x%2==0 for x in a)
assert j == 363
rows = [(e,c[e,0],c[e,1]) for e in (2,3)]
assert rows == [(2,80,78),(3,74,72)]
print(rows)

