"""One four with packets of indices 1,1 at five,seven and a sparse thirteen."""
from math import gcd
from pairs import centered
from itertools import product
from collections import defaultdict

def initial():
    n,p = 60,13
    signs = (-1,1)
    L = 16*9*p*gcd(*(x**n-1 for x in (2,3,p)))
    assert L == 6814407600 and L % 35 == 0
    assert all(pow(q,h+n,L)==pow(q,h,L) for q,h in ((2,4),(3,2),(p,1)))

    def valid(x):
        return abs(centered(x,5)) <= 1 and abs(centered(x,7)) <= 2
    coeff = 1,5,7,35
    even = set()
    for c,s,i,u in product(coeff,signs,range(2,64),range(1,62)):
        x = s*c*pow(2,i,L)*pow(3,u,L)%L
        if (1+2*x)%p or not valid(x):
            continue
        if i<4 and 2*c*2**i<=169:
            continue
        if u<2 and 2*c*3**u<=169:
            continue
        even.add(2*x%L)
    assert len(even)==1510

    hits = set()
    for a in range(2,62):
        P,h = pow(p,2*a-1,L),pow(p,a-1,L)
        A = {s*c*P%L for c,s in product((5,7,35),signs) if valid(s*c*P)}
        full = {s*c*P*pow(3,u,L)%L for c,s,u in product(coeff,signs,range(62))
                if (c>1 or u) and valid(s*c*P*pow(3,u,L))}
        partial = set()
        for c,s,u in product((7,35),signs,range(1,62)):
            x = s*c*pow(3,u,L)
            if abs(centered(x,p)) > 3 or (u==1 and 6*c<=169):
                continue
            if valid(x*h):
                partial.add(x*h%L)
        pairs = defaultdict(list)
        for x,e in product(A,even):
            if gcd(e,x,35)>1:
                pairs[(-1-x-e)%L].append((x,e))
        for y,z in product(full|partial,partial):
            for x,e in pairs.get((y+z)%L,()):
                hits.add((a,x,y,z,e))

    assert len(hits)==62
    return hits
def coeff(x,p):return abs(centered(-x,p))
def valid(x):return coeff(x,5)<=1 and coeff(x,7)<=2
def tags(L,a):
    D=defaultdict(list)
    p=13
    for i,b,c,s in product(range(64),range(62),(1,5,7,35),(1,-1)):
      for h in ((0,) if i else (1,2)):
        if i and (h!=0 or not b or i<2):continue
        if not i and not h:continue
        value=s*2**i*3**b*c*13**(a*h-1 if h else 0)
        if not valid(value):continue
        D[value*(2 if i else 1)%L].append((i,b,c,s,h))
    return D
def verify():
    n=180
    L=6814407600
    K=16*27*13*gcd(*(x**n-1 for x in (2,3,13)))
    assert K%L==0 and all(pow(x,n+h,K)==x**h for x,h in [(2,4),(3,3),(13,1)])
    survivors=set()
    for a,x,y,z,e in initial():
        D=tags(L,a)
        for A in range(a,n+2,60):
            def terms(X,ev):
                out=[]
                for i,b,c,s,h in D[X]:
                    if bool(i)!=ev:continue
                    for j in ([i] if i<4 else range(i,n+4,60)):
                        for u in ([b] if b<2 else range(b,n+3,60)):
                            t=(s*pow(2,j,K)*pow(3,u,K)*c*pow(13,A*h-1 if h else 0,K)*(2 if j else 1))%K
                            assert t%L==X
                            out.append((t,j,u,c,s,h))
                return out
            E=defaultdict(list)
            for r in terms(e,True):E[(-1-r[0])%K].append(r[1:])
            for X,Y,Z in product(*(terms(v,False) for v in (x,y,z))):
                for V in E.get((X[0]+Y[0]+Z[0])%K,()):
                    survivors.add((A,X[1:],Y[1:],Z[1:],V))
    assert survivors=={
        (2,(0,0,7,-1,2),(0,1,5,1,2),(0,4,35,1,1),(4,5,7,-1,0)),
        (2,(0,0,35,1,2),(0,3,1,-1,2),(0,4,35,1,1),(4,5,7,-1,0))}
    assert all(b%6==4 for a,b,z,s in product(range(12),range(12),range(1,12,2),(1,-1))
               if (2**a*3**b*7*13**z+s)%5==0 and (2**a*3**b*5*13**z+s)%7==0
               and (2**a*3**b*35+s)%13==0)
    V=set()
    for i,c,h in product(range(1,n+4),(1,7),(13,2197)):
        x=2**i*c*h
        if abs(centered(x,5))!=1 or abs(centered(x,7))>2:continue
        if h==13 and (c!=7 or abs(centered(x//h,13))>3):continue
        V.add(centered(-x,5)*x%K)
    assert len(V)==184
    target=(1-27*2197+27216)%K
    for i,c,u in product(range(2,n+4),(1,7),range(1,n+3)):
        x=2**i*3**u*c
        if abs(centered(x,5))!=1 or abs(centered(x,7))>2:continue
        assert (target-centered(-x,5)*x)%K not in V
    print("Simple seven, isolated thirteen   rows 62   lifted 2   completions 0")
if __name__=='__main__':
    verify()
