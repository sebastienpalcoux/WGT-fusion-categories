"""Signed triple tests when a mixed five has only two as a neighbor and eleven is sparse."""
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
    hs=[max(1,h) for h in hs]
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
        yield a,b,c


def exact_value(exps, hs):
    # exps is (v2,v3,v11,v5), with last entry exact.
    if all(a < h for a,h in zip(exps,hs)):
        return 5**exps[-1]*prod(p**a for p,a in zip(BASES,exps))
    return None


def compatible(row, hs):
    for x in row:
        d = exact_value(x, hs)
        if d is not None and d < 1293:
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


def stage(jj,n, previous=None):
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
            mod=4 if jj==1 and scale==2 else scale
            if mod*d % 7 == 1:
                d = (-d) % L
            if mod*d % 7 != 6:
                continue
            if jj==1: d=d*scale%L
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
    from fractions import Fraction as F
    w=F(1,64)
    def c(b):return w-F(1,b*b)
    for j,expected in ((1,[300,3,2,0]),(2,[413,5,2,0])):
        previous=None
        for n,goal in zip((36,180,540,5940),expected):
            previous=stage(j,n,previous)
            assert len(previous[1])==goal
        print('Sparse eleven and a mixed five, seven index',j,expected)
        R=F(1,10**8)+F(4,16)+F(j,7)+(70-7*j)*w-1
        assert R<21*c(121)+16*c(10)
        R-=11*c(121)
        H=min(3*c(42),6*c(42)+4*c(6))
        if j==1:
            assert R<F(20611,100000)
            assert R<min(8*(c(10)+c(50)),22*w-F(4,25))+H
            for x in range(3):
                extra=3 if x==2 else 1
                cost=20*c(10)+6*c(42)+2*x*c(6)+extra*c(40)+(1+(x>0))*c(12)
                assert cost>R
        else:
            assert R<F(23960,100000)
            assert R<8*(c(10)+c(50))+4*c(42)+min(c(12)+c(10),c(30))
    print('All costs exceed the respective allowances.')
if __name__=='__main__':verify()
