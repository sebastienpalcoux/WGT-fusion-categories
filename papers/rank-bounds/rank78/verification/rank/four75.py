"""Extra odd labels outside H5 union H7 with two fours and four ordinary packets."""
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
            if z%7==w%7==0:continue
            if not budget(V+(z,w)):continue
            T=(y,z,w)
            if not all(gcd(x,u,L)>1 and pair(x,u) for x,u in combinations(T,2)):continue
            if any(sum(k(x,p) for x in T)%2==0 for p in P):continue
            for signs in product((-1,1),repeat=3):
                target=(-1-sum(x*s for x,s in zip(T,signs)))%L
                for eta,d in even[target]:
                    if d%5 and d not in V:continue
                    if int(z%7==0)+int(w%7==0)+int(d%5==0 and d%7==0)>1:continue
                    if any(sum(k(x,p)*s for x,s in zip(T,signs))+2*eta*k(d,p)!=1 for p in P):continue
                    if not all(gcd(x,d,L)>1 and pair(x,d) for x in T):continue
                    matches.add((V,T,signs,d,eta))
    return matches

def fiveodd():
    available=sorted({3**b*c%L for b in range(63) for c in (5,55,65,715)
                      if allowed(0,b,c) and abs(k(3**b*c,7))==1})
    def value(T):
        return (sum(k(x,7)*x for x in T)%L,
            sum(k(x,7)*k(x,11) for x in T),sum(k(x,7)*k(x,13) for x in T))
    stats=[]
    for V in EXPECTED:
        h,=[x for x in V if x%7]
        if h%2:continue
        A=[x for x in available if budget(V+(x,)) and all(pair(x,y) for y in V)]
        lookup=defaultdict(list)
        for Z in combinations_with_replacement(A,2):
            lookup[value(Z)].append(Z)
        matches=set()
        for T in combinations_with_replacement(A,3):
            x,y,z=value((h,)+T)
            for Z in lookup.get(((1-x)%L,-1-y,-1-z),()):
                if T[-1]>Z[0]:continue
                R=T+Z
                if gcd(h,*R,L)>1 or not budget(V+R):continue
                if all(pair(a,b) for a,b in combinations(R,2)):
                    matches.add(R)
        stats.append((len(A),len(matches)))
    return stats

def verify():
    S=limited_t4()
    assert len(S)==4
    assert all(len(set(T))==3 and sum(signs)==-1 for V,T,signs,d,eta in S)
    assert {T for V,T,signs,d,eta in S}=={(1001,1365,1485),(7371,715,8505)}
    assert fiveodd()==[(49,0),(21,0),(49,0),(48,0)]
    print("Two fours, four ordinary packets   t=4 patterns 4   t=8 matches 0")

if __name__=="__main__":verify()
