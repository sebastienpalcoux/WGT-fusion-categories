"""Four simultaneous packets, index two at thirteen."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod
from more import period
from pairs import centered, exponent_pairs
from fourpack import DIVISORS

P = (5,7,11,13)
J = (1,1,1,2)
C = prod(P)
L = period(60)
H = 16*27*C
assert L % H == 0 and C == 5005


def k(d,p):
    return centered(-d*(2 if p==13 else 1),p)


def pair(x,y):
    """Omit the test on reaching a truncated power of two or three."""
    if x==y:return True
    g = gcd(x,y,H)
    bound = prod(p for p in P if x%p and y%p)
    return g%16 == 0 or g%27 == 0 or 2*g > bound


def allowed(a,b,c):
    F=[2**a,3**b]+[p for p in P if not c%p]
    d=2**a*3**b*c
    if sum(u>1 for u in F)<2 or any(d%p and 2*d<=p*max(F) for p in P):
        return False
    return all(k(d,p)**2 <= {5:1,7:1,11:8,13:20}[p] for p in P)


def budget(row):
    return all(sum(k(x,p)**2 for x in row) <= (22 if p==13 else p-1) for p in P)


def quartets():
    # Distinct residues have well-defined coordinates by direct test.
    codes = {}
    for (a,b),c in product(exponent_pairs(60),[d for d in DIVISORS if d%5]):
        if not allowed(a,b,c):
            continue
        d = 2**a*3**b*c % L
        assert d not in codes
        codes[d] = a,b,c
    odd = [x for x in codes if x%2]
    even = [x for x in codes if not x%2]
    print(len(odd),len(even))
    costs = {d:k(d,5)*d for d in codes}
    weights = {d:tuple(k(d,5)*k(d,p) for p in P[1:]) for d in codes}

    # Group modulo H, matching the signed sum there and all cross sums.
    even_groups = defaultdict(list)
    for y in even:
        even_groups[y%H].append(y)
    mixed = defaultdict(set)
    for x,y in product(odd,even_groups):
        z = even_groups[y][0]
        need = tuple(-a-i-j for i,j,a in zip(weights[x],weights[z],J[1:]))
        mixed[(1-costs[x]-costs[z])%H,need].add((x,y))
    lookup = {costs[y]%L:y for y in even}
    assert len(lookup) == len(even)
    out = set()
    for groups in ({x:[x] for x in odd}, even_groups):
        for I,K in combinations_with_replacement(groups,2):
            u,v = groups[I][0], groups[K][0]
            key = (costs[u]+costs[v])%H, tuple(i+j for i,j in zip(weights[u],weights[v]))
            for t,group in mixed.get(key,()):
                for x,y in product(groups[I],groups[K]):
                    z = lookup.get((1-costs[x]-costs[y]-costs[t])%L)
                    if z is None or z%H != group:
                        continue
                    R = tuple(sorted((x,y,z,t)))
                    if R in out or gcd(*R,6*C) != 1:
                        continue
                    if any(not pair(a,b) for a,b in combinations(R,2)) or not budget(R):
                        continue
                    if len(set(R)) == 4 and sum(k(d,5) for d in R):
                        continue
                    if any(k(v,13)%2 and R.count(v)==1 for v in R): continue
                    out.add(R)
    print(len(out))

    # Repeat the signed sum on all representatives at the lifted modulus.
    W = 2*period(360)
    assert W%L == 0 and 32*(2**360-1)%W == 0 and 27*(3**360-1)%W == 0
    lifted = {}
    for d in set().union(*out):
        a,b,c = codes[d]
        A = [a] if a<4 else range(a,365,60 if b else 180)
        B = [b] if b<3 else range(b,363,60)
        lifted[d] = {k(d,5)*2**u*3**v*c%W for u,v in product(A,B)}
        assert all(z%L == costs[d]%L for z in lifted[d])
    rows = []
    for R in sorted(out):
        A,B,U,V = (lifted[x] for x in R)
        sums = {(a+b)%W for a,b in product(A,B)}
        if any((1-u-v)%W in sums for u,v in product(U,V)):
            rows.append(R)
    print(len(rows))
    return rows,codes



from qmom77 import d, modulus, lift, traces


def verify():
    raw,codes=quartets()
    R={tuple(map(codes.get,r)) for r in raw}
    n=60
    totals=[]
    for m in (180,360,720,1440,2880,5760):
        R=lift(R,n,m,n==60)
        n=m
        totals.append(len(R))
    assert totals==[6,7,6,15,11,6]
    Z,a,b=modulus(n)
    assert (a,b)==(9,3)
    ctr=[]
    for r in sorted(R):
        low=min(d(t) for t in r if t[0]<a and t[1]<b)
        assert low<=256256 and low**4<2**80
        for i,j in product(range(max(2,max(t[0]for t in r)),80),
                           range(max(2,max(t[1]for t in r)),80)):
            M=2**i*3**j*C
            if low**4<=25*M:continue
            if not any(all((M//p*l+e)%p==0 for p,l in zip(P,J))
                       for e in (-1,1)):continue
            # Both free exponents are below the final period.
            V=tuple(map(d,r))
            assert len(set(V))==4
            assert sum(x*k(x,5) for x in V)==1
            ctr.append((V,i,j))
            I=list(traces(r,5,2,i))
            K=list(traces(r,5,3,j))
            assert len(I)==len(K)==1 and {1,3}<=I[0]&K[0]
            assert 2*gcd(V[1],V[3])<=2*3*5
    assert ctr==[((9009,924,3276,6656),16,4),
                 ((7371,924,16016,22464),16,4)]
    print('Quartet lifts',totals,'CRT candidates',ctr,'joint gcd survivors 0')


if __name__=='__main__':verify()
