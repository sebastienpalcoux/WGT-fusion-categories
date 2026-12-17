"""Exact checks for two ordinary packets and sparse thirteen, rank at most 78."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product


def exclusion(x):
    if (x.m <= 2 and tuple(x.S) == (2, 3, 5, 7, 13) and x.J == {5: 1, 7: 1}
            and 13 in x.sparse and x.edges == {6} and min(x.low[:2]) >= 2):
        return 'single79'


def weight(b):
    return F(1, b*b)


w = weight(8)


def c(b):
    return w - weight(b)


def initial():
    room = F(1, 10**8) + F(1, 5) + F(1, 7) + F(2, 16) + 63*w - 1
    margin = []
    for t in (1, 3):
        cost = ((6-t)*c(42) + t*c(70) + (4-t)*c(20) + (7-t)*c(6)
                + min(2*c(9), c(12)) + 25*c(169))
        margin.append(cost - room)
    assert min(margin) > F(27, 10**6)
    print('Two-digit minimum margin over room', min(margin))


def project():
    valid = []
    for a, b, d, s in product(range(12), range(12), range(1, 12, 2), (-1, 1)):
        z = 2**a * 3**b * 35
        if (z-s) % 13 or any((z*13**d//p - s) % p for p in (5, 7)):
            continue
        assert a == 0 and b in (4, 10)
        valid.append((a, b, d, s))
    print('Residues', valid)
    for x, y, limit in ((2, 3, 120), (3, 2, 82)):
        least = 13**36
        for a, b, d, s in valid:
            for i in range(a if x == 2 else b, limit, 12):
                if i < 2:
                    continue
                z = x**i * 35
                residues = [b if x == 2 else a]
                period = 12
                for g in range(1, 37):
                    Q = 13**g
                    if g > 1:
                        residues = [j for e in residues for j in range(e, 13*period, period)
                                    if (pow(y, j, Q)*z-s) % Q == 0]
                        period *= 13
                    if g >= 3 and g % 12 == d:
                        bound = (x**i * 7 * Q)**3
                        assert bound < 2**1200
                        for e in residues:
                            for j in range(e, 1200, period):
                                assert j < 2 or 125*y**j >= bound
                least = min([least] + residues)
        assert least > 2**80
        print('Small exponent excluded', x, limit, 'least final residue', least)
    assert 96*(10**9//5)**4 < 2**120


def paired_five():
    L = 65520
    assert L % 35 == 0
    for p, h in zip((2, 3, 13), (4, 2, 1)):
        assert pow(p, h + 12, L) == pow(p, h, L)

    def signed(dyads):
        for a, b, e, f in product(dyads, range(14), range(13), (1, 7)):
            v = 2**a * 3**b * 13**e * f
            k = (2-v) % 5 - 2
            if abs(k) == 1 and v % 7 in (0, 1, 6):
                yield (k*v % L, a, b, e, f)

    even = defaultdict(list)
    for y in signed(range(1, 16)):
        even[y[0]].append(y)
    count = 0
    for x, z in product(signed((0,)), signed((11,))):
        for y in even[(1-x[0]-2*z[0]) % L]:
            count += 1
            assert any(e == 0 and a < 4 and f*2**(a+1) <= 169
                       for _, a, b, e, f in (x, y, z))
    print('Equal-pair residues before and after the gcd test', count, 0)


def packet_seven():
    delta = F(4, 10**9)
    assert F(1, 120) > F(2, 241) + delta
    assert F(7, 120*241) > F(1, 4200) + delta
    assert F(49, 120*241*4200) > delta
    assert min(abs(F(4, 1134)-F(1, b)) for b in (283, 284)) > delta
    assert F(1, 545) > F(2, 1134) + F(2, 30618) + delta
    assert F(1, 591) < F(2, 1134) - F(2, 30618) - delta
    for b in range(546, 591):
        if b % 49 in (7, 42):
            assert b in (546, 581)
    assert 4*weight(30618) + (F(4, 30618) + delta)**2 < F(22, 10**9)


def profiles():
    # t common positions, x pairs on H7 only, y pairs on highest ternary
    # positions, s sixes, e fixed eighteens, z further pairs, l free slots.
    room = F(1, 5) + F(1, 7) + 65*w - 1 + F(1, 10**18) - 13*c(169)
    for t in (1, 3):
        m = 6 - t
        for x, y in product(range(m//2+1), range(3)):
            high = 2 + max(3, 2*y)
            for s in range(2*(x+y), 27):
                e = 3*(s % 2)
                z = s//2 - x - y
                l = 52 - 4 - m - high - s - e - 2*z
                if l < 0:
                    continue
                cost = ((4+high)*c(10**9) + m*c(42) + s*c(6) + (e+2*z)*c(18))
                if cost <= room:
                    assert t == 3 or x == 2
                    yield t, x, y, s, e, z, l


K = 3000


def slots():
    profiles_seen = Counter()
    nodes = 0
    candidates = 0

    def test(low, high, n, pairs, current):
        # Remaining weight belongs to [low, high].
        nonlocal nodes, candidates
        nodes += 1
        if high < 0 or low > n*w + 2*pairs*weight(18):
            return
        if not pairs and low <= n*w <= high:
            candidates += 1
        if not pairs and not n:
            return
        for i, b in enumerate(current):
            mult = 2 if pairs else 1
            upper = mult*weight(b)
            lower = 0 if b == K+1 else upper
            if pairs:
                if low > n*w + pairs*upper:
                    break
                test(low-upper, high-lower, n, pairs-1,
                     current[i:] if pairs > 1 else free)
            else:
                if low > (n-1)*w + upper:
                    break
                test(low-upper, high-lower, n-1, 0, current[i:])

    for t, x, y, s, e, z, l in profiles():
        profiles_seen[t, x, y] += 1
        seven = F(22, 10**9) if x else 3*weight(120)
        target = 1 - F(1, 5) - F(1, 7) - s*weight(6) - e*weight(18)
        for A in (2, 3, 4):
            pure = 13*weight(13**A)
            low = target - pure - seven - F(1, 10**16)
            high = target - (pure if A < 4 else 0)
            free = sorted({v for a, b, j in product(range(12), range(8), [0, *range(A, 4)])
                           if 8 < (v := 2**a * 3**b * 13**j) <= K}) + [K+1]
            paired = [b for b in free if b % 36 == 18 or b > K]
            test(low, high, l, z, paired if z else free)

    print('Profiles', sorted(profiles_seen.items()), 'total', sum(profiles_seen.values()))
    print('Interval nodes', nodes, 'survivors', candidates)
    assert not candidates


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    initial()
    project()
    paired_five()
    packet_seven()
    slots()
