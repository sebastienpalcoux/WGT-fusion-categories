"""Joint gcd test on the double seven packet, with five present and eleven sparse."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod

BASES = (2, 3, 11)


def modulus(n):
    hs = []
    for p in BASES:
        v = gcd(*(q**n-1 for q in BASES if q != p))
        e = 0
        while v % p == 0:
            v //= p
            e += 1
        hs.append(e)
    L = gcd(*(p**n-1 for p in BASES))*prod(p**h for p,h in zip(BASES,hs))
    assert n % 2 == L % 35 == 0
    assert all(h >= 1 and pow(p,n+h,L) == pow(p,h,L) for p,h in zip(BASES,hs))
    return L, tuple(hs)


def supports():
    # Bits 0,1,2,3 indicate the primes 2,3,11,5 in this order.
    for a,b,c in product(range(1,15), repeat=3):
        if b >= c or a & b & c:
            continue
        if not (a & b and a & c and b & c):
            continue
        if sum(bool(x & 8) for x in (a,b,c)) == 2:
            yield a,b,c


def exact_value(exps, hs):
    # exps is (v2,v3,v11,v5), with last entry exact.
    if all(a < h for a,h in zip(exps,hs)):
        return 5**exps[-1]*prod(p**a for p,a in zip(BASES,exps))
    return None


def compatible(row, hs):
    for x in row:
        d = exact_value(x, hs)
        if d is not None and 10*d <= 1331:
            return False
    for x,y in combinations(row,2):
        g = exact_value(tuple(map(min,x,y)), hs)
        if g is None:
            continue
        if 2*g <= 7:
            return False
        # Odd exponent at least three is necessary for the full 11-part.
        if all(t[2] % 2 == 0 or (t[2] < hs[2] and t[2] < 3) for t in (x,y)):
            if 2*g <= 77:
                return False
    return True


def stage(n, previous=None):
    L, hs = modulus(n)
    if previous is None:
        inputs = supports()
    else:
        old, rows = previous
        M, gs = modulus(old)
        assert n % old == L % M == 0 and all(g <= h for g,h in zip(gs,hs))
        inputs = rows
    powers = [[pow(p,a,L) for a in range(n+h)] for p,h in zip(BASES,hs)]

    @lru_cache(None)
    def terms(t, scale):
        if previous is None:
            f = int(bool(t & 8))
            ranges = [range(1,n+h) if t & (1<<i) else (0,) for i,h in enumerate(hs)]
        else:
            f = t[-1]
            ranges = [(a,) if a < g else range(a,n+h,old) for a,g,h in zip(t,gs,hs)]
        table = defaultdict(list)
        for a,b,c in product(*ranges):
            d = 5**f * powers[0][a] * powers[1][b] * powers[2][c] % L
            if scale*d % 7 == 1:
                d = (-d) % L
            if scale*d % 7 != 6 or (not f and d % 5 != 1):
                continue
            table[d].append((a,b,c,f))
        return table

    result = set()
    for seed in inputs:
        tables = [terms(x,s) for x,s in zip(seed,(2,1,1))]
        i,j,k = sorted(range(3), key=lambda i:len(tables[i]))
        vals = [0,0,0]
        for x,y in product(tables[i],tables[j]):
            z = (1-x-y) % L
            if z not in tables[k]:
                continue
            vals[i],vals[j],vals[k] = x,y,z
            for row in product(*(t[v] for t,v in zip(tables,vals))):
                if compatible(row, hs):
                    result.add(row)
    terms.cache_clear()
    return n, result


def verify():
    previous = None
    counts = []
    for n in (60,180,540,5940):
        previous = stage(n, previous)
        counts.append(len(previous[1]))
    print("Double seven with sparse eleven", counts)
    assert counts == [38,3,1,0] and not previous[1]


if __name__ == '__main__':
    verify()
