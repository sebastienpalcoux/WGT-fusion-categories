"""Three ordinary packets at 5,7,q with q=17,19."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd

from more import five_quartets, period, seven_extension
from pairs import centered, exponent_pairs


def k(d, p):
    return centered(-d,p)


def ordinary(q, r):
    rows = five_quartets(q,1,r)
    counts = Counter()
    for v in rows:
        assert sum(d % 2 for d in v) == 1
        n = sum(k(d,7)**2 for d in v)
        counts[n] += 1
        if n == 3:
            assert q == 17
            assert tuple(v) == (476,4131,78336,82944)
            assert len(set(v)) == 4 and sum(k(d,5) for d in v) != 0
        else:
            assert n in (1,5)
            seven_extension(v,q,1,r)
    assert counts == ({1:15,3:1,5:15} if q==17 else {1:14,5:18})
    return [v for v in rows if sum(k(d,7)**2 for d in v)==1]


def odd_four(q,r,rows):
    L = period(r)
    J = (5,7,q)

    def eligible(a,b,c):
        factors = (2**a,3**b,gcd(c,5),gcd(c,7),gcd(c,q))
        if sum(t>1 for t in factors) < 2:
            return False
        d = 2**a*3**b*c
        for p in J:
            if d%p and (2*d <= p*max(factors) or
                        abs(k(d,p)) > (1 if p<10 else 3 if q==17 else 4)):
                return False
        return True

    def meets(u,v):
        z = gcd(u,v,L)
        return z>1 and all(2*z>p for p in J if u%p and v%p)

    def budget(X):
        return all(sum(k(d,p)**2 for d in X) <= p-1 for p in J)

    powers = defaultdict(list)
    even = defaultdict(list)
    odd = set()
    for (a,b),c in product(exponent_pairs(r),(1,5,7,q,35,5*q,7*q,35*q)):
        if not eligible(a,b,c):
            continue
        d = 2**a*3**b*c % L
        powers[d].append(a)
        if a:
            for s in (-1,1):
                even[2*s*d % L].append((s,d))
        elif d % 5 == 0:
            odd.add(d)
    omit_q = [d for d in odd if d % q]
    counts = Counter()
    for v in rows:
        if not all(d in powers for d in v):
            continue
        if not all(meets(x,y) for x,y in combinations(v,2)):
            continue
        counts['quartets'] += 1
        assert max(min(powers[d]) for d in v) >= 3
        y = next(d for d in v if d%2)
        assert y%q == 0
        for z,w in product(omit_q,odd):
            if w%q and z>w:
                continue
            T = y,z,w
            if not all(meets(x,t) for x,t in combinations(T,2)):
                continue
            if any(sum(k(x,p) for x in T)%2!=1 for p in J):
                continue
            if not budget(v+(z,w)):
                continue
            counts['triples'] += 1
            patterns = []
            for signs in product((-1,1),repeat=3):
                Z = [s*x for s,x in zip(signs,T)]
                for eta,d in even.get((-1-sum(Z)) % L,()):
                    if d%5 and d not in v:
                        continue
                    if any(sum(k(t,p) for t in Z)+2*eta*k(d,p)!=1 for p in J):
                        continue
                    if not all(meets(t,d) for t in T):
                        continue
                    patterns.append((signs,d))
            if patterns:
                counts['one'] += 1
            for (A,d),(B,e) in combinations(patterns,2):
                if sum(a!=b for a,b in zip(A,B))!=2 or not meets(d,e):
                    continue
                if d == e and d%5 and v.count(d)<2:
                    continue
                if not budget(v+(z,w)+tuple(x for x in (d,e) if x%5==0)):
                    continue
                raise AssertionError((v,T,A,d,B,e))
    data = counts['quartets'], counts['triples'], counts['one']
    assert data == ((9,1989,18) if q==17 else (6,880,0))
    print('Three packets 5,7,%d   quartets, triples, one pattern %s   two patterns 0' % (q,data))


def fixed():
    L = 27*7*gcd(3**36-1, 7**36-1)
    assert L == 138181680
    left = {(1+5*7**d-5*3**e)%L for d in range(1,37) for e in range(2,39)}
    right = {(3**b*7**c)%L for b in range(1,39) for c in range(1,37)}
    assert (len(left),len(right)) == (1332,1368)
    assert left.isdisjoint(right)
    print('Four primes, packet five, six fours   fixed odd tests 0')


def verify():
    fixed()
    for q,r in ((17,48),(19,36)):
        # The CRT on the packet powers fixes the possible two-parts.
        for a,b,s in product(range(r),range(r),(-1,1)):
            if all((2**a*3**b*(35*q//p)+s)%p==0 for p in (5,7,q)):
                assert (a%4==2 if q==17 else a%6==0)
        odd_four(q,r,ordinary(q,r))


if __name__ == '__main__':
    verify()
