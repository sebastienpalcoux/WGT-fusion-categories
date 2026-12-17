"""Four ordinary packets 5,7,11,17 with 2-part eight."""
from itertools import combinations,combinations_with_replacement,product
from math import gcd,prod
from four17 import k,P,C
from more import legitimate
from collections import defaultdict

def eligible(a,b,c):
    return legitimate(a,b,c,P,[1]*4) and all(k(2**a*3**b*c,p)**2<=p-3 for p in P)

def pair(x,y):
    return 2*gcd(x,y)>prod(p for p in P if x%p and y%p)

def budget(T):
    return all(sum(k(x,p)**2 for x in T)<=p-1 for p in P)

def exact():
    all5=[2**a*3**b*c for a,b,c in product(range(4),range(37),[1,7,11,17,77,119,187,1309]) if eligible(a,b,c)]
    assert len(all5)==225
    pairs=defaultdict(list)
    for x,y in combinations_with_replacement(all5,2):
        if not pair(x,y):continue
        pairs[k(x,5)*x+k(y,5)*y].append((x,y))
    out=set()
    for t,A in pairs.items():
        for R,S in product(A,pairs.get(1-t,())):
            V=R+S
            if gcd(*V)>1 or not budget(V):continue
            if any(sum(k(x,5)*k(x,p) for x in V)!=-1 for p in P[1:]):continue
            if any(not pair(x,y) for x,y in product(R,S)):continue
            if len(set(V))==4 and sum(k(x,5) for x in V):continue
            out.add(tuple(sorted(V)))
    assert not out
    print("Four ordinary packets 17, dyadic exponent 3",len(all5),"quartets",len(out))

def verify():
    assert all((2**240-1)%p==(3**240-1)%p==0 for p in P)
    pairs=[(a,b,s)for a,b,s in product(range(1,241),range(1,241),(-1,1)) if all((2**a*3**b*(C//p)+s)%p==0 for p in P)]
    assert len(pairs)==60 and {(a%4,(2*a+b)%240,s)for a,b,s in pairs}=={(3,125,1)}
    exact()
if __name__=="__main__":
    verify()
