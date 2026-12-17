"""Degree equations and the P-intersection for simultaneous 72 and 288."""
from itertools import combinations_with_replacement, product

degrees = [(-2)**a * (-5)**b for a in range(1, 6) for b in range(1, 4)]
partners = (-375, -75, 75, 375)
count = [0, 0, 0]
left = []
for r, s, y, z in product(degrees, degrees, partners, partners):
    if r + y - s - z != 360:
        continue
    for a, b in combinations_with_replacement(degrees, 2):
        d = r, s, a, b
        if 1 + 3*r - sum(d) + 3*y != 216:
            continue
        assert 1 + 3*s - sum(d) + 3*z == -864
        for mask in product((0, 1), repeat=4):
            if any(t and w % 8 == 0 for t, w in zip(mask, d)):
                continue
            base = 1 - sum(t*w for t, w in zip(mask, d))
            if (base + 3*r*mask[0] + 3*y) % 8:
                continue
            if (base + 3*s*mask[1] + 3*z) % 32:
                continue
            count[0] += 1
            if not any(mask):
                continue
            count[1] += 1
            if any(t and abs(w) in (10, 20) and d.count(w) == 1
                   for t, w in zip(mask, d)):
                continue
            count[2] += 1
            left.append((d, y, z, mask))

assert count == [12, 7, 1]
assert left == [((-50, 40, -50, -80), 75, -375, (1, 0, 1, 0))]
print(count, left)
