"""Nonzero residues at degree 48. No data files needed."""
from itertools import combinations_with_replacement as choose
from math import gcd

T = sorted((x for x in range(-19600, 19601)
            if x % 3 == 1 and abs(x) >= 4 and 19600 % x == 0
            and x % 7), key=abs)


def forms():
    for t in T:
        options = [x for x in T if t % x == 0]
        for n in [3, 4]:
            for a in choose(options, n):
                if sum(a) == (n - 3)*t:
                    yield 'R'+str(n), a, (-1,)*n, (1,)*n, t
        for u in options:
            yield 'W', (u, u), (2, -1), (2, 1), t
    for a, b in choose(T, 2):
        if 2*b % a or 2*a % b:
            continue
        t = -a-b
        if t in T:
            yield 'D', (a, b), (2, 2), (2, 2), t
    for u in T:
        for v, w in choose(T, 2):
            if 2*(v+w) % u or (u-w) % (3*v) or (u-v) % (3*w):
                continue
            t = v+w-u
            if t in T:
                yield 'F', (u, v, w), (2, -1, -1), (2, 1, 1), t


def verify():
    rows = []
    for label, r, f, a, t in forms():
        assert all((x+y*t) % (3*x) == 0 for x, y in zip(r, f))
        h = [y*t//x for x, y in zip(r, f)]
        words = tuple(sorted(c % 7 for c, n in zip(h, a) for j in range(n)))
        rows.append((label, r, t, h, words))
    allowed = set()
    nonzero = set()
    for label, r, t, h, words in rows:
        if 16 not in r or t % 5 == 0:
            continue
        assert all(gcd(x, 35) == 1 for x in r)
        for x, c in zip(r, h):
            if x != 16:
                continue
            if c == -1:
                allowed.add(words)
            else:
                assert c == 2 and t == 16
                assert label in ('W', 'F') and len(set(r)) == 1
                assert h[0] == c
                nonzero.add(label)
    print('zero at X', sorted(allowed))
    print('nonzero at X', sorted(nonzero))
    assert nonzero == {'W', 'F'}
    matches = set()
    for label, r, t, h, words in rows:
        if words not in allowed:
            continue
        for i, (x, c) in enumerate(zip(r, h)):
            if abs(x) not in (5, 25) or c % 7 != 6:
                continue
            assert label in ('F', 'W') and i > 0 and x == r[0]
            matches.add((label, x, t))
    print('odd matches', sorted(matches))
    assert sorted(matches) == [(k, x, t) for k in ('F', 'W')
                               for x, t in [(-5, -5), (-5, 100), (25, 25)]]

if __name__ == '__main__':
    verify()

