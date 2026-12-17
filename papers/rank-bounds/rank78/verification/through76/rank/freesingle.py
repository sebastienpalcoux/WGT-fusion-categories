"""Three packet primes and one prime with a single active position per phase."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod, isqrt

from more import period
from pairs import centered, exponent_pairs, shift_candidates


def check(p, packets, n, a=2):
    C = prod(packets)
    divisors = (1,)
    for t in packets:
        divisors += tuple(t*x for x in divisors)
    P = p**(2*a-1)
    powers = tuple(p**i for i in range(a))+(P,)
    assert p**a < 2*C
    R = isqrt(P+P//p-1)
    L = period(n)
    assert L % (16*27*C) == 0 and packets[0] == 5 and max(packets) < 16*2

    def allowed(i,b,c,h,exact=False):
        factors = [q for q in packets if c % q == 0]
        if i:
            factors.append(2**i)
        if b:
            factors.append(3**b)
        if h > 1:
            factors.append(h)
        if len(factors) < 2:
            return False
        d = prod(factors)
        for q in packets:
            if d % q:
                v = centered(-d,q)
                if v*v > q-1 or (q == 5 and abs(v) != 1):
                    return False
                if 2*d <= q*max(factors):
                    return False
        if h != P:
            if exact or (i < 4 and b < 3):
                if abs(centered(d,P)) > R or d < P-R:
                    return False
            elif L%p==0 and h > 1 and abs(centered(d//h,p))*h > R:
                return False
            if exact and 2*d <= p**a*max(factors):
                return False
        return True

    def pair(x,y,exact=False):
        g = gcd(x,y) if exact else gcd(x,y,16*27*C)
        if not exact and (x in hits and y in hits):return True
        if g < 2:
            return False
        if exact or p == 1 or g % p:
            if any(g <= q and x % q and y % q for q in packets):
                return False
        if exact:
            h = max(gcd(x,P),gcd(y,P))
            if h < P and g < P//h:
                return False
        return True

    # The three odd terms in the eight-odd-position case.
    odd = set()
    b = 0
    while 3**b <= (C*P+1)**2:
        for c,h in product(divisors,powers):
            if allowed(0,b,c,h,True):
                d = 3**b*c*h
                odd.update((d,-d))
        b += 1
    for x,y in combinations_with_replacement(sorted(odd),2):
        z = -1-x-y
        if z < y or z not in odd:
            continue
        row = (x,y,z)
        if any(not pair(i,k,True) for i,k in combinations(row,2)):
            continue
        if any(sum(centered(d,q)**2 for d in row) > q-1 for q in packets):
            continue
        if sum(centered(d,P)**2 for d in row) >= P+P//p:
            continue
        raise AssertionError((p,packets,row))
    length = len(odd)

    # The other case has three signed odd and three signed even terms.
    odd, even = set(),set()
    hits=set()
    for (i,b),c,h in product(exponent_pairs(n),divisors,powers):
        if i and b and c == C and (p == 1 or h > 1):
            continue
        if not allowed(i,b,c,h):
            continue
        d = 2**i*3**b*c*h
        for x in (d,-d):
            if i:
                even.add(x % L)
            elif centered(-x,5) >= 0:
                odd.add(x % L)
                if h>1:hits.add(x%L)
    parity = {x:sum((centered(x,q) % 2) << j for j,q in enumerate(packets))
              for x in odd}
    goal = (1 << len(packets))-1
    possible = shift_candidates(odd, even, L)
    found=set()
    for x in sorted(v for v in odd if v % 5):
        for y in sorted(odd):
            if y % 5 and y < x:
                continue
            if not pair(x,y):
                continue
            for z in possible(x,y):
                if z < y or parity[z] != goal ^ parity[x] ^ parity[y]:
                    continue
                h = -(1+x+y+z)//2
                for t in (h,h+L//2):
                    if (x+t)%L in even and (y+t)%L in even and (z+t)%L in even:
                        found.add((x,y,z,t))
    assert not found,(p,a,packets,len(found),sorted(found)[:3])
    return length,len(odd),len(even)


def verify():
    counts = []
    for q,n,ps in ((11,60,(17,19,23)),(13,36,(17,19,23,29)),
                   (17,48,(11,13,19,23,29,31)),(19,36,(11,13,17,23,29,31))):
        for p in ps:
            counts.append(check(p,(5,7,q),n))
    counts.extend(check(7,(5,11,13),60,a) for a in (2,3))
    for p,q,n in ((11,13,60),(11,17,48),(11,19,36),(13,17,48),(13,19,36)):
        counts.append(check(p,(5,q),n))
    total=tuple(map(sum,zip(*counts)))
    print("Extended single-phase tests",len(counts),"list totals",total,"survivors 0")


if __name__=='__main__':
    verify()
