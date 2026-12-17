"""Arbitrary attached prime at 176400 squared, no simultaneous 5,p activity."""
from collections import Counter
from itertools import product
from math import isqrt


def profiles(p, a):
    """Low p-inertia orbits. Each item is (degree, size, G_ii, G_i0)."""
    options = []
    for x, y, z in product((1, 2, 4, 8, 16), (1, 3, 9), (1, 7, 49)):
        d, g = x*y*z, min(x*y, x*z, y*z)
        for n in range(2, 30):
            if (p-1) % n or n*g < p-1:
                continue
            for u in range(1, 30//n+1):
                if (u-a*d*d) % 5 or n*u >= 30:
                    continue
                limit = isqrt(min(30*u-n*u*u, a*(30-a)//n))
                for k in range(-limit, limit+1):
                    if (k-a*d) % 5 == 0:
                        options.append((d, n, u, k))

    def rec(rows, start, room):
        yield rows
        for j in range(start, len(options)):
            d, n, u, k = options[j]
            if n*k*k > room:
                continue
            more = rows+[options[j]]
            M = sum(s for e, s, v, h in more)
            if all(h*h+M+s*(v*v-1) <= 30*v for e, s, v, h in more):
                yield from rec(more, j, room-n*k*k)

    yield from rec([], 0, a*(30-a))


def compatible(a, I, w, h, p):
    if not I:
        assert w > 0
        return (5*h+25*35280) % p == 0
    for i, (d, n, u, k) in enumerate(I):
        if 30*u < k*k+n*u*u+25*w:
            return False
        rows = {(k+n*u*d, 30*u-k*k-n*u*u)}
        others = [(e, m) for e, m, b, l in I[:i]+I[i+1:]]
        if w:
            others.append((35280, w))
        for e, m in others:
            nxt = set()
            for residue, room in rows:
                limit = isqrt(room//m)
                for y in range(-limit, limit+1):
                    if (y-a*d*e) % 5 or y == 0:
                        continue
                    nxt.add((residue+m*y*e, room-m*y*y))
            rows = nxt
        if not any(residue % p == 0 for residue, room in rows):
            return False
    return True


def verify():
    if not __debug__:
        raise RuntimeError('Run without the Python -O option.')
    ct = Counter()
    for p in range(962, 4802):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        ct['primes'] += 1
        if not any((p-1) % n == 0 and p-1 <= 400*n for n in range(1, 13)):
            continue
        ct['ternary'] += 1
        for a in range(1, 30):
            if a % 5 == 0:
                continue
            for I in profiles(p, a):
                ct['low'] += 1
                for w in range(6 if p <= 1440 else 1):
                    for h in range(-2, 3):
                        if (w == 0 and h != 0) or (w and (h-a*7056) % 5):
                            continue
                        if w*h*h > 5:
                            continue
                        if a*a+sum(n*k*k for d, n, u, k in I)+w*h*h*25 > 30*a:
                            continue
                        if (a+sum(n*d*k for d, n, u, k in I)+w*h*5*35280) % p:
                            continue
                        ct['vacuum'] += 1
                        assert not compatible(a, I, w, h, p), (p, a, I, w, h)
    print(dict(ct))
    print('Survivors: 0')


if __name__ == '__main__':
    verify()
