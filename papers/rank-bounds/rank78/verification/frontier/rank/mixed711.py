"""Seven mixed with two, packets at five and eleven, six fours."""
from collections import defaultdict
from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod
from pairs import exponent_pairs,centered
from more import period

P = 5,11
n,L,H = 60,period(60),16*27*385
assert L%H==0 and 3**11>386**2


def k(x,p):
    return centered(-x,p)


def allow(a,b,c):
    pp = [e for e in (2**a,3**b,gcd(c,5),gcd(c,7),gcd(c,11)) if e>1]
    if len(pp)<2 or (c==385 and b):
        return False
    d = prod(pp)
    return all(k(d,p)**2<=p-3 and (d%p==0 or 2*d>p*max(pp)) for p in P)


def pair(x,y,dyadic=True):
    g = gcd(x,y,H)
    bound = prod(p for p in P if x%p and y%p)
    return g%16==0 or g%27==0 or 2*g>(2 if dyadic else 1)*bound


def odd_test():
    odd,even,exact = set(),set(),set()
    signs = defaultdict(set)
    for (a,b),c in product(exponent_pairs(n),(1,5,7,11,35,55,77,385)):
        if not allow(a,b,c):
            continue
        for s in (-1,1):
            d = s*2**a*3**b*c
            signs[d%L].add(s)
            if not a and b<=10:
                exact.add(d)
            if not a and k(d,5)<0:
                continue
            (even if a else odd).add(d%L)
    assert (len(exact),len(odd),len(even))==(54,250,26240)

    triples = []
    for x,y in combinations_with_replacement(sorted(exact),2):
        z = -1-x-y
        if z<y or z not in exact:
            continue
        T = x,y,z
        if any(not pair(u,v) for u,v in combinations(T,2)):
            continue
        if any(sum(k(u,p)**2 for u in T)>p-1 for p in P):
            continue
        if sum(u<0 for u in T)==2:
            triples.append(T)
    assert triples==[(-891,-55,945)]
    assert abs(1-3*k(891,5)*891)==2674 and 2674%191==0

    four = set()
    for x in (v for v in odd if v%5):
        for y,z in combinations_with_replacement([v for v in odd if pair(v,x)],2):
            if bool(y%5)!=bool(z%5) or not pair(y,z):
                continue
            if (k(x,11)+k(y,11)+k(z,11))%2==0:
                continue
            h = -(1+x+y+z)//2
            for d in (h,h+L//2):
                e,f,g = (x+d)%L,(y+d)%L,(z+d)%L
                if e not in even or f not in even or g not in even:
                    continue
                row = (x,y,z,e,f,g)
                if any(sum(k(v,p)**2 for v in row)>p-1 for p in P):
                    continue
                if any(not pair(u,v) for u,v in combinations(row,2)):
                    continue
                four.add((x,e,*sorted(((y,f),(z,g)))))
    bases = [(-231,55,945,-616,-330,560),(2079,-55,945,594,-1540,-540)]
    assert all(signs[x%L]=={1 if x>0 else -1} for t in bases for x in t)
    assert four=={(x%L,e%L,*sorted(((y%L,f%L),(z%L,g%L)))) for x,y,z,e,f,g in bases}
    return bases+[(-891,-55,945,-55,945,-55,945)]


def extensions(base):
    code,costs = {},{}
    look = defaultdict(list)
    for (a,b),c in product(exponent_pairs(n,1),(1,7,11,77)):
        if not allow(a,b,c):
            continue
        v = 2**a*3**b*c%L
        assert v not in code
        code[v] = a,b,c
        costs[v] = k(v,5)*v
        look[costs[v]%L].append(v)
    R = [abs(d)%L for d in base]
    S = [d for d in R if d%5]
    target = 1-sum(k(d,5)*d for d in S)
    goal = -1-sum(k(d,5)*k(d,11) for d in S)
    cap = 10-sum(k(d,11)**2 for d in R)
    partial = [d for d in code if all(pair(d,x,False) for x in S) and k(d,11)**2<=cap]
    found,passed = set(),set()
    for z in combinations_with_replacement(partial,3-len(S)):
        for y in look.get((target-sum(costs[x] for x in z))%L,()):
            X = (*z,y)
            if sum(k(d,11)*k(d,5) for d in X)!=goal:
                continue
            if sum(k(d,11)**2 for d in X)>cap:
                continue
            T = tuple(S)+X
            if gcd(*T,6*77)!=1:
                continue
            if any(not pair(x,y,False) for x,y in combinations(T,2)):
                continue
            if len(set(T))==4 and sum(k(x,5) for x in T):
                continue
            ext = tuple(sorted(code[x] for x in X))
            found.add(ext)
            # Some term in the principal seven scalar product is negative.
            if any(abs(k(x,7))<=2 and k(x,5)*k(x,7)<0 for x in T):
                passed.add(ext)
    return len(found),passed


def verify():
    result = [extensions(b) for b in odd_test()]
    assert [a for a,b in result]==[2,0,5]
    assert not result[0][1] and not result[1][1]
    assert result[2][1]=={((2,4,11),(4,2,1),(8,0,11)),
                           ((2,4,11),(4,62,1),(68,0,11))}
    print("Mixed seven, packets 5,11   six-hit or odd rows 2,1   extensions 2,0,5   negative product 0,0,2")

if __name__=='__main__':
    verify()
