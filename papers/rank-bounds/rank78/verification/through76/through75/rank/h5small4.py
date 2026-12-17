"""A five-packet at small dyadic exponents with seven sparse."""
from itertools import product
from collections import defaultdict
from math import gcd

def S(i,j,h,L):
    d=2**i*3**j*7**h
    if d%5 in (1,4):
        s=1 if d%5==4 else -1
        return (s*d%L,(i,j,h,s))

def initial():
    n=60
    L=9*7*gcd(3**n-1,7**n-1)
    assert (3**2*(3**n-1))%L==(7*(7**n-1))%L==0
    X=[S(i,0,h,L) for i,h in product((2,3,4),range(1,n+1))]
    Y=[S(0,j,r,L) for j,r in product(range(1,n+2),range(1,n+1))]
    A=[S(u,v,0,L) for u,v in product((2,3,4),range(1,n+2))]
    Z=defaultdict(list)
    for w,q,s in product((1,2,3,4),range(n+2),range(n+1)):
        if not(q+s) or w==1 and (not q or not s):continue
        v=S(w,q,s,L)
        if v:Z[v[0]].append(v[1])
    X,A,Y=[list(filter(bool,B))for B in (X,A,Y)]
    assert (len(X),len(A),len(Y),len(Z))==(90,91,1830,7501)
    rows=set()
    for (x,U),(a,V) in product(X,A):
        need=(1-x-a)%L
        for y,W in Y:
            z=(need-y)%L
            if z in Z:
                for T in Z[z]:
                    R=tuple(sorted((U,V,W,T)))
                    if len(set(R))==4 and sum(r[-1] for r in R):continue
                    rows.add(R)
    return rows

def refine(rows,n=120,b=2,h=1):
    L=3**b*7**h*gcd(3**n-1,7**n-1)
    assert n%60==0 and 3**b*(3**n-1)%L==7**h*(7**n-1)%L==0
    out=set()
    def lift(v,start,stop):
        return [v]if v<start else range(v,n+max(2,stop),60)
    for R in rows:
        terms=[]
        for i,j,r,s in R:
            D=defaultdict(list)
            for u,v in product(lift(j,2,b),lift(r,1,h)):
                if n==420:
                    assert len(set(R))==4
                    if j==0 and (v==1 or v%2==0):
                        continue
                D[(s*2**i*3**u*7**v)%L].append((i,u,v,s))
            terms.append(D)
        A,B,C,D=terms
        sums={(x+y)%L for x,y in product(A,B)}
        if any((1-u-v)%L in sums for u,v in product(C,D)):
            out.add(R)
    return out
def verify():
    rows=initial()
    counts=[len(rows)]
    for n,b,h in ((120,2,1),(180,3,1),(420,2,2)):
        rows=refine(rows,n,b,h)
        counts.append(len(rows))
    assert counts==[93,13,12,0]
    print("Sparse 7 with packet 5 and small dyadic exponent",counts)

if __name__=="__main__":
    verify()
