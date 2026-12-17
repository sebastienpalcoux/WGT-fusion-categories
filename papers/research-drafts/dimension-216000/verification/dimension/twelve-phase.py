"""Two linear tests for the signed homogeneous lists at gamma squared minus one."""
from collections import Counter
from pathlib import Path
from runpy import run_path


hom = run_path(str(Path(__file__).with_name("twelve-hom.py")))
profiles, mv, gauss, eye = (hom[s] for s in ("profiles", "mv", "gauss", "eye"))
counts = Counter()
for j, (m, M, a, U, V, f) in enumerate(profiles(), 1):
    n = len(m)
    c = mv(M, a)
    for e in (1, 4):
        if any(x%5 and (x-e*y)%5 for x, y in zip(c, a)):
            continue
        J = [i for i, x in enumerate(c) if x%5]
        H = [i for i in J if a[i] == 4]
        if not H:
            continue
        counts[e, 0] += 1
        assert all(x%5 for x in f)
        # The residual multipliers of the phase vectors form a line.
        A = [[e*M[i][k] - 9*(i == k) for k in J] for i in J]
        assert len(list(gauss(A, len(J)))) == 4  # gauss omits the zero vector
        counts[e, 1] += 1
        # Neutral transfer. Degree 36 only requires a row relation.
        R = []
        for x, row, unit in zip(a, M, eye(n)):
            if x == 4:
                R.append(tuple(e*b-9*z for b, z in zip(row, unit)))
            elif x != -8:
                R.extend([row, unit])
        # Active transfer. Only nontrivial pairs of degree 72 can contribute.
        for x, (row, t) in zip(f[n:], U+V):
            if x != -8 or t == 1:
                R.append(row)
        if any(any(y[i] for i in H) for y in gauss(R, n)):
            counts[e, 2] += 1
assert j == 363
rows = [(e, *(counts[e, i] for i in range(3))) for e in (1, 4)]
assert rows == [(1, 50, 50, 0), (4, 54, 54, 0)]
print(rows)

