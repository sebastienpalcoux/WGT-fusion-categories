"""Bounds on exponents for a seven-packet of index two in four primes."""
from collections import defaultdict
from itertools import product

from sevenrare import centered
from more import period


def terms(p,q,t):
    high = {2:39, 3:38, 5:36}
    low = {2:2, 3:2, 5:1}
    out = defaultdict(list)
    for i,j,s in product(range(low[p],high[p]+1),range(low[q],high[q]+1),(-1,1)):
        d = s*p**i*q**j
        if (t*d+1) % 7 == 0:
            out[centered(d)].append((i,j))
    return out


def joint(q,n):
    L = period(n)
    assert L % (16*27*7*q) == 0
    # Three choices of moving place at index two. The last two
    # choices put the coefficient of magnitude two at index one.
    for mode in range(5):
        def first(i,p,high):
            for sign,b in product((-1,1),range(2,high+1)):
                d = sign*q*p**b
                if mode < 3:
                    if ((1+(mode == i))*d+1) % 7 == 0:
                        yield d
                else:
                    k = 1+(mode == i+3)
                    if (d+k) % 7 == 0:
                        yield k*d

        last = set()
        for sign,i,b in product((-1,1),range(3,n+4),range(2,n+3)):
            z = sign*2**i*3**b
            if ((1+(mode == 2))*z+1) % 7 == 0 and (z-1) % q == 0:
                last.add(z % L)
        r = n if 16*(2**n-1) % L == 0 else 3*n
        assert 16*(2**r-1) % L == 0 and 27*(3**n-1) % L == 0
        for x,y in product(first(0,3,n+2),first(1,2,r+3)):
            assert (1-x-y) % L not in last
    print("Four primes, packets 7 and",q,"  three-place profiles 0")


def verify():
    joint(11,60)
    joint(13,36)
    counts = []
    for u in range(3):
        odd, five, three = [terms(p,q,1+(i == u))
                            for i,(p,q) in enumerate(((3,5),(2,5),(2,3)))]
        count = 0
        for x,y in product(odd,five):
            z = centered(1-x-y)
            if z not in three:
                continue
            count += 1
            for (b,c),(i,v),(j,w) in product(odd[x],five[y],three[z]):
                assert c != v or c % 2 == 0
                assert max(i,j) >= (3 if u == 0 else 7)
                assert max(b,w) >= 5
                assert max(c,v) >= 3
        counts.append(count)
    assert counts == [10,4,7]
    print("Doubled seven, four primes   triples",counts,"   exponent bounds 3 5 3")


if __name__ == '__main__':
    verify()

