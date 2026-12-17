#!/usr/bin/env python3
"""Several neutral labels of degree 144 at ordinary 216000 squared."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt


def two(x):
    return x & -x


def singleton_thousand():
    odd = [s*3**a*5**b for s, a, b in product((-1, 1), range(1, 4), range(1, 4))
           if (a, b) != (3, 3)]
    for t in combinations_with_replacement(odd, 3):
        if (2001 + sum(t) - 288) % 1152 == 0:
            raise RuntimeError(('singleton 1000', t))
    print('singleton 1000:', 0)


def partner_lists(m, A):
    z = []
    for b in range(-isqrt(A), isqrt(A)+1):
        if b % 10 != 2 or two(b) > 8:
            continue
        for j in (1, 2, 3):
            r = two(b)*5**j
            if r % 3 != 1:
                r = -r
            z.append((b, r))
    for P in combinations_with_replacement(z, m):
        left = A-sum(b*b for b, r in P)
        if left < 0:
            continue
        if any(r % 25 and P.count((b, r)) == 1 for b, r in P):
            continue
        yield P, left


def main(m, a):
    odd = sorted(s*3**j*5**k for s, j, k in product((-1, 1), (1, 2), (1, 2, 3)))
    A = 2048+32*a-a*a-256*m
    size, coef = {2:(1, 2), 3:(3, 1), 4:(0, 1)}[m]
    tv = defaultdict(list)
    for t in combinations_with_replacement(odd, size):
        tv[(coef*sum(t)) % 1152].append(t)
    pv = defaultdict(list)
    choices = [p for p in range(-isqrt(A), isqrt(A)+1) if p % 2 and p % 5 == coef]
    for p in product(choices, repeat=size):
        pv[coef*sum(p)].append(p)
    count = Counter()
    for P, left in partner_lists(m, A):
        count['partners'] += 1
        tt = 288*m - m - 2*sum(r for b, r in P)
        pp = (32-a)*m - 2*sum(b for b, r in P)
        for t in tv[tt % 1152]:
            for p in pv[pp]:
                if any(t[i] == t[i+1] and p[i] > p[i+1] for i in range(size-1)):
                    continue
                left1 = left - sum(y*y for y in p)
                if left1 < 0 or left1 % 25:
                    continue
                count['arrays'] += 1
                if m == 3:
                    if any(x % 125 == 0 for x in t+tuple(r for b, r in P)):
                        if all(abs(x) != 45 for x in t):
                            continue
                    count['full'] += 1

                    def possible(b, r):
                        return any((1+2*r+sum(t)-2*d-288) % 1152 == 0
                                   and a+2*b+sum(p)-2*y == 32
                                   for d, y in zip(t, p))
                    if not any(possible(b, r) for b, r in P):
                        continue
                    if any(P.count((b, r)) == 1 and not possible(b, r) for b, r in P):
                        continue
                if m == 2:
                    csum = (coef*sum(t)-tt)//128
                    if P == ((-8, 1000),)*2 and csum % 2:
                        continue
                if m == 4:
                    if any(r == 1000 and P.count((b, r)) == 1 for b, r in P):
                        continue
                raise RuntimeError(('unresolved', m, a, P, p, t))
    print('m', m, dict(count), 'remaining', 0)


if __name__ == '__main__':
    singleton_thousand()
    for m, a in ((2, 31), (3, 27), (4, 23)):
        main(m, a)
