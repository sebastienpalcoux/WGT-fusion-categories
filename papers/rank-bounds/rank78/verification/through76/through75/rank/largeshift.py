"""Three packet tests with six fours, with or without a sparse five."""
from itertools import combinations,combinations_with_replacement,product
from math import gcd,prod,isqrt
from more import period
from pairs import centered,exponent_pairs,shift_candidates

FAMILIES = {
    7:(23,29,31),
    11:(17,23,29,31),
    13:(17,19,23,29,31),
    17:(19,23,29),
    19:(23,),
}


def check(Q,n,a=0):
    C = prod(Q)
    doubled = Q[0]==7
    assert (doubled and Q==(7,11,13)) or (not a and Q[0]==5)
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
                if v*v>q-3 or (q==Q[0] and abs(v)!=1):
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
    if Q==(5,11,19):
        assert triples=={(-1045,-495,1539),(-495,209,285)}
    else:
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
            elif centered(-x,Q[0])>=0:
                odd.add(x%L)

    parity = {x:sum((centered(x,q)%2)<<j for j,q in enumerate(used)) for x in odd}
    goal = (1<<len(used))-1
    possible = shift_candidates(odd,even,L)
    for x in sorted(v for v in odd if v%Q[0]):
        for y in sorted(odd):
            if y%Q[0] and (doubled or y<x):
                continue
            for z in possible(x,y):
                if (doubled and z%7) or z<y or parity[z]!=goal^parity[x]^parity[y]:
                    continue
                h = -(1+x+y+z)//2
                for t in (h,h+L//2):
                    if (x+t)%L in even and (y+t)%L in even and (z+t)%L in even:
                        raise AssertionError((Q,a,x,y,z,t))
    return length,len(odd),len(even)


def five1119():
    assert check((5,11,19),60)==(70,374,26186)
    L=period(180)
    assert L==189891760908049200 and L%1045==0
    full=set()
    for (i,b),c in product(exponent_pairs(180,1),(1,11,19,209)):
        if not b and c==1:
            continue
        d=2**i*3**b*c
        if abs(centered(d,5))!=1:
            continue
        if abs(centered(d,11))>2 or abs(centered(d,19))>4:
            continue
        full.add((-centered(d,5)*d)%L)
    first={x for x in full if x%3}
    assert (len(full),len(first))==(33844,168)
    assert not any((-1538-x-y)%L in full for x in first for y in full)
    print("Three packets 5,11,19: no completions.")



def verify():
    five1119()
    rows = [check((5,p,q),60 if p<=13 else 48 if p==17 else 36)
            for p in FAMILIES for q in FAMILIES[p]]
    print("Six fours, five-packets",len(rows),"list totals",tuple(map(sum,zip(*rows))),
          "survivors 0")
    rows = [check((7,11,13),60,a) for a in (0,2,3,4)]
    assert rows == [(68,305,15004),(182,894,45492),(150,1155,51728),(200,1470,55338)]
    L = period(60)
    fixed,moving = set(),set()
    for (i,b),h,c in product(exponent_pairs(60,1),(1,5,125),(1,11,13,143)):
        d = 2**i*3**b*h*c
        for x in (d,-d):
            if (x+1)%7==0:
                fixed.add(x%L)
            if (2*x+1)%7==0:
                moving.add(x%L)
    assert len(fixed)==len(moving)==13526
    assert not any((1-12375-x)%L in moving for x in fixed)
    print("Six fours, doubled seven",rows,"two triples, no extensions")


if __name__=="__main__":
    verify()
