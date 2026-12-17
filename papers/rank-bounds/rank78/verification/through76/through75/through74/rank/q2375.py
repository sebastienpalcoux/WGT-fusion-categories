"""Six fours and packet primes 5,7,11,23."""
from itertools import product, combinations
from math import gcd, prod
from pairs import centered, exponent_pairs
from more import period
from collections import defaultdict
P=(5,7,11,23)
C=prod(P)
divs=[d for d in range(1,C+1) if C%d==0]
def valid(row,S,mult):
    H=16*27*prod(S)
    for x,y in combinations(row,2):
        g=gcd(H,x,y)*(23 if x in mult and y in mult else 1)
        if (g%16 and g%27 and g<=prod(p for p in S if x%p and y%p)):return False
    return all(sum(centered(x,p)**2 for x in row)<=p-1 for p in S)
def lists(n,S):
    L=period(n)
    assert L%(16*27*prod(S))==0
    odd,even=defaultdict(set),defaultdict(set)
    for (a,b),c in product(exponent_pairs(n),divs):
        if a and b and c==C:continue
        d=2**a*3**b*c
        fs=[p for p in P if not c%p]+([2**a] if a else [])+([3**b] if b else [])
        if len(fs)<2 or any(d%p and 2*d<=p*max(fs) for p in S):continue
        for t in (-1,1):
            d=t*2**a*3**b*c%L
            if not a and d%5 not in (0,4):continue
            if any(centered(d,p)**2>p-3 for p in S):continue
            (even if a else odd)[d].add((a,b,c,t))
    return odd,even
def verify():
    S=P[:-1]
    n=60
    L=period(n)
    A,E=lists(n,S)
    first=[a for a in A if a%5]
    B=[e for e in E if not e%5]
    B3=[e for e in B if e%3]
    assert (len(A),len(E),len(first),len(B),len(B3))==(688,49238,136,30256,1608)
    mult={z for z,B in (A|E).items() if any(c%23==0 for a,b,c,t in B)}
    T=set()
    for a in first:
        for e in B if a%3 else B3:
            f=(-1-a-e)%L
            if f in E and valid((a,e,f),S,mult):
                T.add((a,e,f))
    assert len(T)==43
    rows=set()
    for a,e,f in T:
        for x in A:
            y=(x+f-e)%L
            g=(a+e-x)%L
            if y not in A or g not in E:continue
            if any(sum(centered(z,p) for z in (a,x,y))%2==0 for p in S):continue
            U=(a,x,y,g,e,f)
            if valid(U,S,mult):rows.add(U)
    print('Six fours and single 23   projected triples and signed rows',len(T),len(rows))
    assert {tuple(centered(z,L) for z in U) for U in rows}=={
        (-231,945,55,-616,560,-330)}
    assert centered(55,23)**2>23-3

if __name__=='__main__':verify()
