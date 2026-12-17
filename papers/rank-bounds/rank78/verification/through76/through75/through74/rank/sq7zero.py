"""One label at each nontrivial seven phase, with a five-packet."""
from collections import defaultdict
from math import gcd
from itertools import product

def modulus(n):
    L=16*(27 if n%18==0 else 9)*7*gcd(2**n-1,3**n-1,7**n-1)
    assert all((p**(a+n)-p**a)%L==0 for p,a in [(2,4),(3,3 if n%18==0 else 2),(7,1)])
    return L

def verify():
    n=60
    L=modulus(n)
    assert L==6814407600
    def terms(A,B,H):
        for a,b,h in product(A,B,H):
            d=2**a*3**b*7**h
            if d%5 in (1,4):
                s=1 if d%5==4 else -1
                yield s*d%L,(a,b,h,s)
    A=defaultdict(list)
    for d,r in terms(range(5,n+5),range(3,n+3),(0,)):A[d].append(r)
    Z=defaultdict(list)
    for d,r in terms(range(5,n+5),range(3,n+3),range(n+1)):Z[d].append(r)
    rows=set()
    for a in range(2,2+n):
        P=2*a-1
        X=list(terms(range(2,n+4),(0,),(P,)))
        Y=list(terms((0,),range(1,n+2),(P,)))
        ZP=list(terms(range(1,n+4),range(0,n+2),(P,)))
        ZH=list(terms(range(2,n+4),range(2,n+3),(a-1,)))
        slots=defaultdict(list)
        for d,R in ZP+ZH:slots[d%144].append((d,R))
        for (x,U),(y,V) in product(X,Y):
            need=(1-x-y)%L
            for z,T in slots[need%144]:
                w=(need-z)%L
                if w in A:
                    for W in A[w]:rows.add((a,U,V,W,T))
            if need%144:continue
            for w in A:
                z=(need-w)%L
                for T,W in product(Z.get(z,()),A[w]):
                    rows.add((a,U,V,W,T))
    assert len(rows)==40
    zrows=[]
    L2=modulus(180)
    assert L2%L==0
    for a,U,V,W,T in rows:
        def lift(z,start,stop):
            return [z] if z<start else range(z,stop+180,60)
        def expansions(R):
            x,y,h,s=R
            return {(s*2**i*3**j*7**k)%L2 for i,j,k in product(lift(x,4,6),lift(y,2,4),lift(h,1,120))}
        A,B,C,D=map(expansions,(U,V,W,T))
        sums={(x+y)%L2 for x,y in product(A,B)}
        if any((1-x-y)%L2 in sums for x,y in product(C,D)):
            zrows.append((a,U,V,W,T))
    assert len(zrows)==4
    L3=16*9*49*gcd(2**420-1,3**420-1,7**420-1)
    assert all((p**(a+420)-p**a)%L3==0 for p,a in [(2,4),(3,2),(7,2)])
    assert L3%L==0
    for a,U,V,W,T in zrows:
        assert U[2]==V[2]==T[2]==2*a-1 and T[0]==2 and T[2]!=a-1
        def lift(z,start,stop):
            return [z] if z<start else range(z,stop+420,60)
        def chain(R):
            x,y,h,s=R
            return {s*2**i*3**j%L3 for i,j in product(lift(x,4,6),lift(y,2,4))}
        A,B,C,D=map(chain,(U,V,W,T))
        sums={(x+y+z)%L3 for x,y,z in product(A,B,D)}
        hits=[(i,j,w) for i,j in product(sums,C)for w in lift(U[2],2,122)if (i*7**w+j-1)%L3==0]
        assert not hits
    print("Single 7 with packet 5",len(rows),len(zrows),"survivors",0)
if __name__=='__main__':
    verify()
