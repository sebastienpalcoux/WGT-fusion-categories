"""Three principal proper positions at seven, mixed only with two."""
from itertools import combinations,combinations_with_replacement,product
from math import gcd,prod
from pairs import centered, exponent_pairs
from more import period

def triple(q,n):
    L=period(n)
    H=16*27*35*q
    assert L%H==0
    def k(x,p):
        return centered(-x,p)
    R={1:{},2:{}}
    for (a,b),c in product(exponent_pairs(n),(1,5,q,5*q)):
        pp=[w for w in (2**a,3**b,gcd(c,5),gcd(c,q)) if w>1]
        if not 2<=len(pp)<=3:continue
        d=prod(pp)
        if k(d,5)**2>1 or k(d,q)**2>q-3 or abs(k(d,7))>2:continue
        if any(2*d<=p*max(pp) for p in (5,7,q) if d%p):continue
        R[abs(k(d,7))].setdefault((k(d,7)*d)%L,[]).append(d%L)
    def pair(x,y):
        g=gcd(x,y,H)
        c=7*(5 if x%5 and y%5 else 1)*(q if x%q and y%q else 1)
        return g%16==0 or g%27==0 or 2*g>c
    ans=[]
    for a,b in combinations_with_replacement(R[1],2):
        t=(1-a-b)%L
        if t not in R[2]:continue
        for r in product(R[1][a],R[1][b],R[2][t]):
            if gcd(*r,H)!=1:continue
            if any(not pair(x,y) for x,y in combinations(r,2)):continue
            if any(sum(k(x,p)**2 for x in r)>p-1 or sum(k(x,p)*k(x,7) for x in r)!=-1 for p in (5,q)):continue
            ans.append(r)
    return len(R[1]),len(R[2]),ans

def verify():
    for q,n,x,y in ((11,60,1543,1519),(13,36,659,627)):
        A,B,C=triple(q,n)
        assert (A,B,C)==(x,y,[])
        print("Mixed seven, packets 5 and",q,"signed counts",A,B,"survivors",len(C))

if __name__=='__main__':
    verify()
