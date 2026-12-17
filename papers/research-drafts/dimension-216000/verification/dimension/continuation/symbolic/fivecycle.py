"""Symmetric circulant test for neutral cycles at five."""
from collections import Counter
from itertools import combinations
from math import isqrt

def parameters(n):
    for a in (1, 2):
        limit = isqrt(225 - n)
        for m in range(-limit, limit + 1):
            if (a*n - m) % 5:
                continue
            d = (a*n - m) // 5
            top = (224 - a*a*n + 10*a*d) // 25
            for h in range(d, top + 1, 2):
                if not 0 <= n*h - d*d <= 9*(n-1):
                    continue
                lower = max(2*(2*q+1)*(d*d-h) - 4*q*(q+1)*(n-1) - h
                            for q in range(-2, 6))
                if n*(h*h + lower) <= d**4 + 9*(n*h - d*d):
                    yield a, d, h

def halves(length, d, h):
    if h < abs(d) or (h-d) % 2 or length*h < d*d:
        return
    if d == h:
        for support in combinations(range(1, length + 1), d):
            yield dict.fromkeys(support, 1)
        return
    if length:
        for v in range(-isqrt(h), isqrt(h) + 1):
            for half in halves(length - 1, d - v, h - v*v):
                if v:
                    half[length] = v
                yield half

def rows(n, d, h):
    fixed = range(-isqrt(h), isqrt(h) + 1)
    for x in fixed:
        for y in (fixed if n%2 == 0 else (0,)):
            if (d-x-y) % 2:
                continue
            for half in halves((n-1)//2, (d-x-y)//2, (h-x*x-y*y)//2):
                row = list(half.items())
                row.extend((n-i, u) for i, u in half.items())
                if x:
                    row.append((0, x))
                if y:
                    row.append((n//2, y))
                yield row

def passes(n, d, h, stats):
    bound = (d**4 + 9*(n*h - d*d)) // n
    for row in rows(n, d, h):
        stats['rows'] += 1
        e = [0]*n
        for i, (x, a) in enumerate(row):
            e[2*x % n] += a*a
            for y, b in row[:i]:
                e[(x+y) % n] += 2*a*b
        if sum(x*x for x in e) > bound:
            continue
        stats['fourth moment'] += 1
        x = [n*y - d*d for y in e]
        cap = 9*n
        for j in range(4):
            x = [sum(v*x[i-k] for i, v in enumerate(x)) for k in range(n)]
            cap *= cap
            if n*x[0] > cap*(n-1):
                stats['power %d' % (4 * 2**j)] += 1
                break
        else:
            yield row

def verify():
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    stats = Counter()
    for n in range(31, 68):
        for a, d, h in parameters(n):
            stats['parameters'] += 1
            for row in passes(n, d, h, stats):
                raise AssertionError((n, a, d, h, row))
    print('31 to 67', dict(stats))
    print('No surviving rows.')

if __name__ == '__main__':
    verify()
