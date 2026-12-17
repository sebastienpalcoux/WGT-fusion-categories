"""Four fours with the packets 5,7,q and a single phase at p=11 or 13."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod
from pairs import centered, exponent_pairs
from more import period

L = period(60)
assert L == 20443222800 and L % (16*27*35*11*13) == 0


def k(x,p):
    return centered(-x,p)


def exponent_test(p,j):
    q = 143//p
    C = q*35
    assert (p**60-1)%C == 0
    assert all((r**60-1)%(C*p)==0 for r in (2,3))
    for a in range(2,32):
        P = p**(2*a-1)
        residues = set()
        for i,u,s in product(range(60),range(60),(-1,1)):
            B = 2**i*3**u*C
            if (B+s)%p:
                continue
            if all((B//t*P*r+s)%t==0 for t,r in ((5,1),(7,j),(q,1))):
                residues.add(i%12)
        target = 3 if p==13 else (3 if j==1 else 7)
        if p==11 and a%2==0:
            target = (target+6)%12
        assert residues == {target}


def large_eleven():
    n = 60
    W = 8*9*11*gcd(*(t**n-1 for t in (2,3,11)))
    assert W == 3407203800
    assert all(m*(t**n-1)%W==0 for m,t in ((8,2),(9,3),(11,11)))
    right = {2**i*3**j%W for i in range(3,63) for j in range(2,62)}
    for c in (35,65,91,455):
        left = {(c*11**r+s)%W for r in range(5,65,2) for s in (-1,1)}
        for h in range(1,911):
            if gcd(h,66*c)==1 and h<=2*c*gcd(h,455//c):
                assert left.isdisjoint(x*h%W for x in right)


def small_alpha(p,a,total):
    q = 143//p
    C = 7*q
    P = p**(2*a-1)
    R = isqrt(P+P//p-1)
    codes = set()
    for i,u,c,h in product(range(4),range(63),(1,7,q,C),tuple(p**v for v in range(a))+(P,)):
        parts = [t for t in (2**i,3**u,h,gcd(7,c),gcd(q,c)) if t>1]
        if len(parts)<2:
            continue
        x = prod(parts)
        if abs(k(x,5))!=1 or abs(k(x,7))>2 or k(x,q)**2>q-3:
            continue
        if any(2*x<=r*max(parts) for r in (5,7,q) if x%r):
            continue
        if h<P:
            if u<3 and 2*x<=p**a*max(parts):
                continue
            if not u and (x<P-R or abs(k(x,P))>R):
                continue
            if h==p and p*abs(k(x//p,p))>R:
                continue
        codes.add(x%L)
    assert len(codes)==total
    def pair(x,y):
        return gcd(x,y,16*27*7*11*13)>=3
    cost = {x:x*k(x,5)%L for x in codes}
    weight = {x:(k(x,5)*k(x,7),k(x,5)*k(x,q)) for x in codes}
    odd = [x for x in codes if x%2]
    even = [x for x in codes if not x%2]
    index = defaultdict(list)
    for x,y in product(odd,even):
        if pair(x,y):
            w = tuple(-1-a-b for a,b in zip(weight[x],weight[y]))
            index[(1-cost[x]-cost[y])%L,w].append((x,y))
    for base in (odd,even):
        for x,y in combinations_with_replacement(base,2):
            w = tuple(a+b for a,b in zip(weight[x],weight[y]))
            for z,t in index.get(((cost[x]+cost[y])%L,w),()):
                row = (x,y,z,t)
                if gcd(*row,6*C*p)>1:
                    continue
                if len(set(row))==4 and sum(k(x,5) for x in row):
                    continue
                if any(sum(k(x,r)**2 for x in row)>r-1 for r in (7,q)):
                    continue
                if all(pair(x,y) for x,y in combinations(row,2)):
                    raise AssertionError((p,a,row))


def small_exponent(p,j,expected):
    q = 143//p
    C = 35*q
    P = p**3
    R = isqrt(P+P//p-1)
    Q = (5,7,q)
    def valid(i,u,c,h,exact):
        parts = [v for v in Q if c%v==0]
        parts.extend(t for t in (2**i,3**u,h) if t>1)
        if len(parts)<2:
            return False
        d = prod(parts)
        if abs(k(d,5))>1 or k(d,q)**2>q-3:
            return False
        if (j==2 and abs(k(d,7))==2) or (j==1 and abs(k(d,7))>2):
            return False
        if any(2*d<=v*max(parts) for v in Q if d%v):
            return False
        if h<P:
            if (not i or not u) and 2*c*h<=p*p:
                return False
            if exact or (i<4 and u<3):
                if d<P-R or abs(k(d,P))>R or 2*d<=p*p*max(parts):
                    return False
            elif h==p and p*abs(k(d//p,p))>R:
                return False
        return True

    choices = (1,5,7,q,35,5*q,7*q,C)
    exact = set()
    assert 3**28>(1+C*P)**2
    for u,c,h in product(range(28),choices,(1,p,P)):
        if 3**u<=(1+C*P)**2 and valid(0,u,c,h,True):
            x = 3**u*c*h
            exact.update((-x,x))
    for x,y in combinations_with_replacement(sorted(exact),2):
        z = -(1+x+y)
        if z<y or z not in exact:
            continue
        D = x,y,z
        if any(gcd(s,t)==1 for s,t in combinations(D,2)):
            continue
        if any(sum(k(v,r)**2 for v in D)>r-1 for r in (5,q)):
            continue
        if sum(k(v,P)**2 for v in D)<=P+P//p-1:
            raise AssertionError((p,j,D))

    odd,even = set(),set()
    lifts = defaultdict(list)
    for (i,u),c,h in product(exponent_pairs(60),choices,(1,p,P)):
        if not valid(i,u,c,h,False):
            continue
        d = 2**i*3**u*c*h
        for sign in (-1,1):
            x = d*sign%L
            if i and j==2 and abs(k(x,7))>1:
                continue
            (even if i else odd).add(x)
            lifts[x].append((sign,i,u,c*h))
    assert (len(exact),len(odd),len(even))==expected
    H = 16*27*C*p
    diff = set()
    for x,y in product(odd,odd):
        if j==2 and x%7 and y%7:
            if abs(k(x,7))!=3 or (x+y)%L:
                continue
        elif j==2 and (abs(k(x,7))==3 or abs(k(y,7))==3):
            continue
        if gcd(x,y,H)>1:
            diff.add((x-y)%L)

    rows = set()
    # e is in [0,L), so -L < target-e < L.
    proxy = even|{e-L for e in even}
    vector = list(even)
    for z in odd:
        if j==2 and abs(k(z,7))>1:
            continue
        target = (-1-z)%L
        for f0 in proxy.intersection(map(target.__sub__,vector)):
            e = target-f0
            f = f0%L
            if e<=f and (e-f)%L in diff:
                rows.add((z,e,f))
    if p==13:
        assert not rows
    else:
        assert rows=={(2079,3407198080,17036022640)}
        z,e,f = next(iter(rows))
        assert lifts[z]==[(1,0,3,77)]
        assert lifts[e]==[(-1,63,0,715)]
        assert lifts[f]==[(1,123,0,455)]
        W = period(180)
        assert W==189891760908049200
        assert all(m*(t**180-1)%W==0 for m,t in ((16,2),(27,3)))
        for u in (3,63,123):
            assert (1+77*3**u-715*2**63+455*2**123)%W
    print("Four fours  p,j",p,j,"  exact,odd,even",expected,"  modular matches",len(rows),"  lifts 0")


def verify():
    cases = {(11,2):(184,952,58776),(11,1):(194,970,74462),(13,1):(186,764,65436)}
    for p,j in cases:
        exponent_test(p,j)
    large_eleven()
    small_alpha(11,3,1160)
    small_alpha(13,2,688)
    for (p,j),expected in cases.items():
        small_exponent(p,j,expected)


if __name__=='__main__':
    verify()
