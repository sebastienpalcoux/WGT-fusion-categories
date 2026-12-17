"""Three versus six proper positions in an ordinary seven-packet."""
from itertools import product
from collections import defaultdict
from math import gcd
from pairs import centered

def modulus(n,v):
    L=16*27*5**v*gcd(2**n-1,3**n-1,5**n-1)
    assert L%7==0
    assert all((q**(b+n)-q**b)%L==0 for q,b in ((2,4),(3,3),(5,v)))
    return L

def verify():
    L=modulus(36,1)
    def terms(p,q,i,j):
        d=defaultdict(list)
        for u,v in product(i,j):
            w=p**u*q**v
            k=centered(-w,7)
            if abs(k) in (1,2):
                d[k*w%L].append((k,u,v))
        return d
    I=range(2,40)
    J=range(2,39)
    K=range(1,37)
    X=terms(3,5,J,K)
    Y=terms(2,5,I,K)
    Z=terms(2,3,I,J)
    rows=set()
    for x,y in product(X,Y):
        for A,B,C in product(X[x],Y[y],Z.get((1-x-y)%L,())):
            if sum(t[0]**2 for t in (A,B,C))==6:
                rows.add((A,B,C))
    assert len(rows)==60
    assert min(max(B[1],C[1]) for A,B,C in rows)==6
    M=modulus(180,2)
    assert M%L==0
    def lifts(t,p,q):
        return {t[0]*p**i*q**j%M
                for i,j in product(range(t[1],184,36),range(t[2],184,36))}
    count=0
    for A,B,C in rows:
        i,j=B[1],C[1]
        if (i-j)%36 and (i+(abs(B[0])==2)-j-(abs(C[0])==2))%36:
            continue
        count+=1
        assert A[1]>=3 and A[2]>=2 and B[1]>=4 and B[2]>=2 and C[1]>=4 and C[2]>=3
        z=lifts(C,2,3)
        for x,y in product(lifts(A,3,5),lifts(B,2,5)):
            assert (1-x-y)%M not in z
    assert count==3
    print("Three terms in H7",len(rows),count,"survivors 0")

if __name__=='__main__':
    verify()
