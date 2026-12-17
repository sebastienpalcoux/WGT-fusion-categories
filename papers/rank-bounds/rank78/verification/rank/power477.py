"""Signed CRT projections to the 2 and 3 exponents."""
from math import prod,lcm
from functools import cache
from itertools import product

@cache
def period(u,v,Q):
    H=set()
    a=1
    while a not in H:
        H.update((a,-a%Q))
        a=a*v%Q
    t=1
    while pow(u,t,Q) not in H:t+=1
    return t,H

def project(data):
    Q=prod(p for p,D in data)
    R=sum(pow(D,-1,p)*(Q//p)*pow(Q//p,-1,p) for p,D in data)%Q
    def residues(u,v):
        t,H=period(u,v,Q)
        return t,tuple(i for i in range(t) if R*pow(u,-i,Q)%Q in H)
    return residues(2,3),residues(3,2)

# A triple (p,N,c) denotes a sparse prime with digit sum at most N.
# If c>0 only the single digit c is allowed.
rows=(
    ({5:1,7:1},((11,2,2),),(11,6,1,0)),
    ({7:1,13:1},((5,3,0),),(2,0,1,0)),
    ({7:1,13:1},((5,1,1),),(2,0,2,0)),
    ({5:1},((7,1,1),(13,1,1)),(2,0,2,0)),
    ({5:1,17:1},((7,2,0),),(4,2,2,0)),
    ({7:1,11:1,13:1},(),(12,2,6,1)),
    ({5:1,11:1,13:1},((7,2,0),),(2,1,4,1)),
    ({5:1,7:1,11:1,13:2},(),(12,4,12,4)),
    ({5:1,7:1},((11,1,1),(13,1,1)),(6,3,2,1)),
    ({5:1,7:2},((11,1,1),(13,1,1)),(6,1,2,1)),
    ({5:1,7:1,11:1},((17,1,1),),(2,1,4,3)),
)
def verify():
    for J,P,(m,r,n,s) in rows:
        h=lcm(*(q-1 for q in J),*(q-1 for q,N,c in P),12)
        def terms(p,N,c):
            for d in range(2,2+h//2):
                if c:yield d,c
                else:
                    for a in range(1,N+1):
                        for b in range(N+1-a):yield d,a+b*p*p
        alive=0
        for choices in product(*(terms(*t) for t in P)):
            W=prod(J)*prod(p**(2*d-1) for (p,N,c),(d,v) in zip(P,choices))
            data=[(q,j*W//q) for q,j in J.items()]
            for (p,N,c),(d,v) in zip(P,choices):
                data.append((p**(1 if len(P)==2 else 3),v*W//p**(2*d-1)))
            (a,A),(b,B)=project(tuple(data))
            if not A or not B:continue
            assert a%m==0 and b%n==0 and all(u%m==r for u in A) and all(v%n==s for v in B),(J,P,choices,(a,A),(b,B))
            if P==((5,1,1),):
                d=choices[0][0]
                assert a%12==b%12==0
                assert all(u%12==(2*d-2)%12 for u in A) and all(v%12==(6-2*d)%12 for v in B)
            if P==((7,1,1),(13,1,1)):
                d=choices[0][0]
                assert a%12==0 and all(u%12==(2-2*d)%12 for u in A)
            alive+=1
        print(J,P,(m,r,n,s),'residual data',alive)
        assert alive
if __name__=='__main__':verify()
