"""The simultaneous orbit polynomials of du4:strong-cap.
Pure Python, all comparisons exact.
"""
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm, prod

P = (3, 5, 7)
heights = tuple(product((1, 2), repeat=3))
all_masks = 1 << len(heights)
all_types = all_masks - 1


def admissible(d, n):
    z = n
    for r in P:
        if d % (r*r):
            z //= gcd(z, r-1)
    for r in (2,)+P:
        if d % (r*r):
            while z % r == 0:
                z //= r
    return z == 1


def gaps(d, n):
    values = []
    for h in heights:
        T = prod(r-1 for r, v in zip(P, h) if d % (r*r) and v == 1)
        degree = prod(r**v for r, v in zip(P, h))
        values.append(lcm(n//gcd(n, T), d//gcd(d, degree)))
    return n*d, tuple(values)


def dominates(A, B):
    m, a = A
    n, b = B
    return ((m & -m) >= (n & -n)
            and all((m*y) % (n*x) == 0 for x, y in zip(a, b)))


@lru_cache(None)
def witnesses(p, q, triangle):
    # q=0 means no restriction from a specified mixed pair.
    cap = p**4-1
    ans = []
    for i, j in product((1, 2), repeat=2):
        u, v = sorted(set(P)-{p})
        d = u**i * v**j
        if q and d % (q*q) == 0:
            continue
        T = (p-1)*(q-1 if q else 1)
        if triangle:
            r = next(r for r in P if r != p and r != q)
            if d % (r*r):
                T *= r-1
        for n in range(1, cap+1):
            if (n & -n) > (T & -T):
                continue
            if not admissible(d, n):
                continue
            A = gaps(d, n)
            if any(dominates(B, A) for B in ans):
                continue
            ans = [B for B in ans if not dominates(A, B)]
            ans.append(A)
    assert ans
    return ans


def weight(M, step):
    k = (2*M-1)//step
    return k*(step & -step).bit_length()-k.bit_count()


def cost(M, steps):
    counts = {}
    for step in set(steps):
        for old, coeff in list(counts.items()):
            joint = lcm(step, old)
            counts[joint] = counts.get(joint, 0)-coeff
        counts[step] = counts.get(step, 0)+1
    return sum(coeff*weight(M, step) for step, coeff in counts.items())


@lru_cache(None)
def costs(A):
    M, steps = A
    return [cost(M, [s for j, s in enumerate(steps) if mask >> j & 1])
            for mask in range(all_masks)]


@lru_cache(None)
def split_two(A, B):
    a, b = costs(A), costs(B)
    ans = []
    for mask in range(all_masks):
        value = a[0]+b[mask]
        sub = mask
        while sub:
            value = min(value, a[sub]+b[mask ^ sub])
            sub = (sub-1) & mask
        ans.append(value)
    return ans


def split_three(A, B, C):
    pair = split_two(A, B)
    return min(pair[all_types ^ m]+c for m, c in enumerate(costs(C)))


def verify():
    bounds = []
    edges = tuple(combinations(P, 2))
    for count in range(4):
        for mixed in combinations(edges, count):
            choices = [sorted(q for q in P if tuple(sorted((p, q))) in mixed) or [0]
                       for p in P]
            def estimate(partners):
                sets = [witnesses(p, q, count == 3) for p, q in zip(P, partners)]
                return max(split_three(*abc) for abc in product(*sets))
            value, partners = min((estimate(a), a) for a in product(*choices))
            print(mixed, partners, value)
            bounds.append(value)
    assert bounds == [1503,1223,1503,2026,998,1041,1793,1793]
    print('overall', max(bounds), 'with a mixed pair', max(bounds[1:]))


if __name__ == '__main__':
    verify()

