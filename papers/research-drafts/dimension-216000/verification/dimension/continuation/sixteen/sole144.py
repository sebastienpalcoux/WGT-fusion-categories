#!/usr/bin/env python3
"""A sole neutral 144 at ordinary 216000 squared."""
from collections import Counter
from itertools import product, combinations_with_replacement
from math import isqrt


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def two(x):
    return x & -x


def initial(a):
    """The six positions in the positive half of the phase sum."""
    odd = [s*3**i*5**j for s, i, j in product((-1, 1), (1, 2), (1, 2, 3))]
    L = isqrt(2048 + 32*a - a*a - 256)
    odd_p = [i for i in range(-L, L+1) if i % 10 == 1]
    for b in range(-L, L+1):
        if b % 10 != 2 or two(b) > 8:
            continue
        for j in (2, 3):
            r = two(b)*5**j
            if r % 3 != 1:
                r = -r
            for t in combinations_with_replacement(sorted(odd), 3):
                W = 1 + 2*r + sum(t)
                if (W-288) % 1152:
                    continue
                d = (1, 144, r) + t
                for p1, p2 in product(odd_p, repeat=2):
                    p3 = 32 - a - 2*b - p1 - p2
                    ps = (p1, p2, p3)
                    if p3 % 10 != 1:
                        continue
                    if any(t[i] == t[i+1] and ps[i] > ps[i+1] for i in (0, 1)):
                        continue
                    p = (a, 16, b) + ps
                    left = 2048 + 32*a - dot(p, p)
                    if left < 0 or left % 100:
                        continue
                    yield p, d, left//100, (W-288)//128


def multiples(t, B):
    return range(-(B//t)*t, B+1, t)


def viable(n, V, C, D, qmax):
    if n == 0:
        return V == C == D == 0
    return abs(V) <= n*qmax and n*(n*qmax**2-D) >= 448*C*C


def lifts(p, d, n, cH):
    """The complementary vacuum column on the six distinguished positions."""
    r = d[2]
    B = isqrt(dot(d, d) + 225**2*100*n)//32
    step = abs(r)//two(r)
    for cR, c0 in product(multiples(step, B), range(-B, B+1)):
        if step == 125 and cR == 0:
            continue
        if (c0-4) % 25:
            continue
        if cR*cR + c0*c0 + cH*cH > B*B:
            continue
        ov = 2048*c0 + 32 - dot(p, d)
        if ov % 100 or abs(ov) > 225*n*100:
            continue
        for c1, c2 in product(*(multiples(abs(t), B) for t in d[3:5])):
            c3 = 9 - c0 - 2*cR - c1 - c2
            if c3 % d[5]:
                continue
            c = (c0, cH, cR, c1, c2, c3)
            if dot(c, c) > B*B:
                continue
            oc = 1-dot(p, c)
            dd = 2048*dot(c, c) + 32*dot(d, c) - dot(d, d)
            if oc % 50 or dd % 100:
                continue
            V, C, D = ov//100, oc//50, dd//100
            if (V-n) % 2 or (D-n) % 8:
                continue
            if not viable(n, V, C, D, 225):
                continue
            yield c, V, C, D


def ternary():
    """Neutral orbit parameters, complementary parameters and orbit sizes."""
    A = [s*2**i*5**j for s, i, j in product((-1, 1), range(7), range(4))
         if i+j and (s*2**i*5**j) % 3 == 1]
    for a, b in combinations_with_replacement(A, 2):
        if (a+2*b) % (3*a) or (b+2*a) % (3*b):
            continue
        yield 'two', (a, b), ((-a-2*b)//3, (-b-2*a)//3), (1, 1)
    for m in (3, 4):
        for d in combinations_with_replacement(A, m):
            for t in A:
                if sum(d) != (m-3)*t or any((x-t) % (3*x) for x in d):
                    continue
                yield 'J'+str(m), d, tuple((x-t)//3 for x in d), (1,)*m
    for u in A:
        for v, w in combinations_with_replacement(A, 2):
            if (u-w) % (3*v) or (u-v) % (3*w) or (-u+2*v+2*w) % (3*u):
                continue
            if v+w-u not in A:
                continue
            yield 'five', (u, v, w), ((-u+2*v+2*w)//3, (u-w)//3, (u-v)//3), (1, 2, 2)


def full():
    found = set()
    for form, a, y, lengths in ternary():
        for h in range(1, 5):
            if not any(abs(t) == 125*two(10*h) and abs(z) == 1250*h
                       for t, z in zip(a, y)):
                continue
            if set(a).isdisjoint((16, -5, -125)):
                continue
            found.add((form, a, y))
            if sum(l for t, z, l in zip(a, y, lengths) if t == -125 and z) < 2:
                raise RuntimeError((form, a, y))
    print('full high triples or quadruples:', sorted(found))


def fill(n, V, C, D):
    """Order residual rows by decreasing loss of the upper bound 75^2 per unit."""
    L = n*75**2-D
    rows = []
    for h, r in product(range(1, isqrt(n)+1), (1, 3, 5, 9, 15, 25, 45, 75)):
        f = two(h)
        for k in multiples(1, isqrt(L//448)//r):
            for q in (-r, r):
                delta = 75**2*h*h-(f*f-16*f*k-512*k*k)*q*q
                if 0 < delta <= L:
                    rows.append((delta, h*h, h*f*q, h*k*q))
    rows.sort(reverse=True)

    def possible(start, n, V, C, L):
        if n < 0 or L < 0 or abs(V) > 75*n or n*L < 448*C*C:
            return False
        if L == 0:
            return C == 0 and (V-75*n) % 150 == 0
        for j in range(start, len(rows)):
            d, a, b, c = rows[j]
            if n*d < L:
                break
            if d <= L and possible(j, n-a, V-b, C-c, L-d):
                return True
        return False

    return possible(0, n, V, C, L)


def main():
    full()
    for a in (-15, 35):
        count = Counter()
        arrays = Counter()
        for p, d, n, cH in initial(a):
            count['initial'] += 1
            if n > 16 or cH != -9:
                raise RuntimeError(('base', p, d, n, cH))
            for c, V, C, D in lifts(p, d, n, cH):
                if not any(abs(t) == 45 for t in d) and any(t % 125 == 0 for t in d):
                    continue
                arrays[d] += 1
                if d not in ((1, 144, 100, -1125, 15, 45), (1, 144, -200, -375, -45, -45),
                              (1, 144, -200, -225, -225, -15)):
                    raise RuntimeError(('array', p, d, c))
                if dot(d, d) + n*100*225**2 >= (375*32)**2:
                    raise RuntimeError(('budget', p, d, c))
                qmax = 75 if any(abs(t) == 45 for t in d) else 45
                if not viable(n, V, C, D, qmax):
                    continue
                count['reduced'] += 1
                if fill(n, V, C, D):
                    raise RuntimeError(('survivor', p, d, c, n, V, C, D))
        print('a', a, 'initial', count['initial'], 'lifts', sorted(arrays.items()),
              'reduced', count['reduced'], 'survivors', 0)


if __name__ == '__main__':
    main()
