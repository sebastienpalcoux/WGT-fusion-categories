"""Four ordinary packets: at least three further positions when m=2."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product,combinations,combinations_with_replacement
from math import gcd
from fourjoint import allowed,k,pair,budget,L,P,DIVISORS
from fourrepeat74 import EXPECTED
from pairs import exponent_pairs

def limited_t4():
    odds=set()
    even=defaultdict(set)
    for (a,b),c in product(exponent_pairs(60),DIVISORS):
        if not allowed(a,b,c):continue
        x=2**a*3**b*c%L
        if abs(k(x,7))>1:continue
        if a:
            for eta in (-1,1):even[2*eta*x%L].add((eta,x))
        elif x%5==0:odds.add(x)
    matches=set()
    for V in EXPECTED:
        y,=[x for x in V if x%2]
        for z,w in combinations_with_replacement(sorted(odds),2):
            if not budget(V+(z,w)):continue
            T=(y,z,w)
            if not all(gcd(x,u,L)>1 and pair(x,u) for x,u in combinations(T,2)):continue
            if any(sum(k(x,p) for x in T)%2==0 for p in P):continue
            for signs in product((-1,1),repeat=3):
                target=(-1-sum(x*s for x,s in zip(T,signs)))%L
                for eta,d in even[target]:
                    if d%5 and d not in V:continue
                    if int(z%7==0)+int(w%7==0)+int(d%5==0 and d%7==0)>2:continue
                    if any(sum(k(x,p)*s for x,s in zip(T,signs))+2*eta*k(d,p)!=1 for p in P):continue
                    if not all(gcd(x,d,L)>1 and pair(x,d) for x in T):continue
                    matches.add((V,T,signs,d,eta))
    return matches

def fourodd():
    V,=[Q for Q in EXPECTED if any(d%2 and d%7 for d in Q)]
    h,=[x for x in V if x%7]
    odd=set()
    even=defaultdict(set)
    for (a,b),c in product(exponent_pairs(60),(5,55,65,715)):
        if not allowed(a,b,c):continue
        d=2**a*3**b*c%L
        if abs(k(d,7))!=1 or not budget(V+(d,)) or not all(pair(d,q) for q in V):continue
        if a:even[k(d,7)*d%L].add(d)
        else:odd.add(d)
    good=[];count=0
    for T in combinations_with_replacement(sorted(odd),4):
        u=(1-sum(k(d,7)*d for d in T+(h,)))%L
        if u not in even:continue
        for e in even[u]:
            count+=1
            R=T+(e,)
            if gcd(*R,h,L)>1 or not budget(V+R) or not all(pair(x,y) for x,y in combinations(R,2)):continue
            if not all(sum(k(x,7)*k(x,p) for x in R+(h,))==-1 for p in (11,13)):continue
            good.append(R)
    print('Four odd outside quartet',len(odd),len(even),count,len(good))
    assert (len(odd),len(even),count)==(49,2851,0)
    return good

def verify():
    Q=limited_t4()
    assert len(Q)==16
    assert all(len(set(T))==3 for V,T,s,d,e in Q)
    kept=[r for r in Q if abs(1+sum(r[2]))==2]
    print('Four odd degrees',len(Q),'after indicator',kept)
    (V,T,s,d,e),=kept
    assert (V,T,s,d,e)==((924,7371,16016,22464),(7371,1485,5005),(-1,-1,-1),6930,1)
    R=V+T[1:]+(d,)
    assert sum(k(x,13)**2 for x in R)==11
    assert sum(k(x,7)*k(x,13) for x in R)==3
    assert all(abs(k(x,7))<=1 for x in R)
    assert not fourodd()
    w=F(1,64)
    def c(b):return w-F(1,b*b)
    for m in (0,1,2):
        allowance=F(1,10**8)+F(m,16)+sum(F(1,p) for p in P)+(39-m)*w-1-4*c(1000)-5*c(42)
        charge=(3*c(16384) if m==2 else 0)+min(4*c(256),c(256)+min(c(243),4*(c(6)+c(486))))
        print('Four-packet allowance',m,allowance,charge-allowance,float(charge-allowance))
        assert charge-allowance>F(31,100000)
if __name__=='__main__': verify()
