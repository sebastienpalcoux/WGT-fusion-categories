"""Three packet tests with six fours, with or without a sparse five."""
from itertools import combinations,combinations_with_replacement,product
from math import gcd,prod,isqrt
from more import period
from pairs import centered,exponent_pairs,shift_candidates

def check(Q,n,a=0):
    C = prod(Q)
    assert Q==(7,11,13)
    divisors = (1,)
    for t in Q:
        divisors += tuple(t*x for x in divisors)
    P = 5**(2*a-1) if a else 1
    powers = tuple(5**i for i in range(a))+(P,)
    R = isqrt(P+P//5-1)
    L = period(n)
    used = tuple(q for q in Q if L%q==0)
    assert Q[:2]==used[:2] and max(Q)<32 and L%5==0

    def allowed(i,b,c,h,exact=False):
        factors = [q for q in Q if c%q==0]
        factors.extend(t for t in (2**i,3**b,h) if t>1)
        if len(factors)<2:
            return False
        d = prod(factors)
        for q in Q:
            if d%q == 0:
                continue
            if exact or q in used:
                v = centered(-d,q)
                if v*v>q-3 :
                    return False
            if 2*d<=q*max(factors):
                return False
        if h<P:
            if exact or (i<4 and b<3):
                if abs(centered(d,P))>R or d<P-R:
                    return False
            elif h>1 and abs(centered(d//h,5))*h>R:
                return False
            if exact and 2*d <= 5**a*max(factors):
                return False
        return True

    def pair(x,y):
        g = gcd(x,y)
        if g<2 or any(g<=q and x%q and y%q for q in Q):
            return False
        H = max(gcd(x,P),gcd(y,P))
        return H==P or g>=P//H

    odd = set()
    b = 0
    while 3**b <= (C*P+1)**2:
        for c,h in product(divisors,powers):
            if allowed(0,b,c,h,True):
                d = 3**b*c*h
                odd.update((d,-d))
        b += 1
    triples = set()
    for x,y in combinations_with_replacement(sorted(odd),2):
        z = -1-x-y
        if z<y or z not in odd:
            continue
        row = (x,y,z)
        if any(not pair(i,j) for i,j in combinations(row,2)):
            continue
        if any(sum(centered(d,q)**2 for d in row)>q-1 for q in Q):
            continue
        if a and sum(centered(d,P)**2 for d in row)>P+P//5-1:
            continue
        triples.add(row)
    assert triples==({(-11375,-1001,12375),(-7371,-5005,12375)} if a==2 else set())
    length = len(odd)

    odd,even = set(),set()
    for (i,b),c,h in product(exponent_pairs(n),divisors,powers):
        if i and b and c==C and (not a or h>1):
            continue
        if not allowed(i,b,c,h):
            continue
        d = 2**i*3**b*c*h
        for x in (d,-d):
            if i:
                even.add(x%L)
            else:
                odd.add(x%L)

    parity = {x:sum((centered(x,q)%2)<<j for j,q in enumerate(used)) for x in odd}
    goal = (1<<len(used))-1
    hits=set()
    possible = shift_candidates(odd,even,L)
    for x in sorted(v for v in odd if v%Q[0]):
        for y in sorted(odd):
            if y%Q[0] and y<x:
                continue
            for z in possible(x,y):
                if z<y or parity[z]!=goal^parity[x]^parity[y]:
                    continue
                h = -(1+x+y+z)//2
                for t in (h,h+L//2):
                    if (x+t)%L in even and (y+t)%L in even and (z+t)%L in even:
                        row=(x,y,z,(x+t)%L,(y+t)%L,(z+t)%L)
                        hits.add(row)
    assert len(hits)==1
    assert all(sum(centered(-d,7)**2 for d in row)>6 for row in hits)
    return length,len(odd),len(even)

def verify():
    sizes=[check((7,11,13),60,a) for a in (0,2,3,4)]
    assert sizes==[(80,392,20644),(212,1232,59234),
                   (204,1668,67942),(252,2100,73958)]
    C=1001
    assert all(pow(r,300,125*C)==1 for r in (2,3))
    pairs=[]
    for a,b in product(range(1,301),repeat=2):
        U=C*2**a*3**b
        for sign in (-1,1):
            if (U+sign)%125:continue
            if all((125*(U//q)+sign)%q==0 for q in (7,11,13)):
                pairs.append((a,b,sign))
    assert pairs==[(5,235,1),(65,55,1),(125,175,1),(185,295,1),(245,115,1)]
    print("Packets 7,11,13",sizes,"CRT",len(pairs))

if __name__=="__main__":
    verify()
