"""Check the negative scalar at a common degree 48, with D_3 zero."""
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'degree144'))
from scalars import choices, weight

def candidates(m,t,p):
    r = 16-t*pow(m,-1,16)%16
    lists = set()
    for L in choices(m,t):
        for j in (3,5,7):
            B = tuple(x for x in L if x[0]%j)
            W = weight(B, j*j if m%(j*j)==0 else j, r)
            if W==0 or (j==3 and r*r>11*W):
                break
        else:
            lists.add(tuple(x for x in L if x[0]%p))
    ans = set()
    for V in lists:
        n = Counter(x for x in V if x[0]%9)
        for c in product(*(range(a+1) for a in n.values())):
            I = tuple(x for x,k in zip(n,c) for _ in range(k))
            if I and (sum(d*k for d,k in I)-r)%p==0:
                ans.add(I)
    return ans

def entries(I,p,a,b,target):
    if b<0 or target*target>b*sum(k*k for d,k in I):
        return
    if not I:
        if target==0:
            yield ()
        return
    d,k = I[0]
    R = isqrt(b)
    for x in range(-R+(a*d+R)%p,R+1,p):
        for v in entries(I[1:],p,a,b-x*x,target-x*k):
            yield (x,)+v

def check(m,t,p,v):
    r = 16-t*pow(m,-1,16)%16
    cases = candidates(m,t,p)
    def cost(x):
        return ((x+p//2)%p-p//2)**2
    seen = set()
    for s in ((2,4) if t==1 else ((p-1)//2,)):
        for u in range(1-p,p):
            if u==0:
                continue
            b = s*p*p-s*s*u*u-2*cost(s*u*48)-s
            for l in range(1-p,p*p):
                if (u-12*l)%p:
                    continue
                a = (p*p-l)*(p+l)-2*cost(l*48)-1
                for I in cases:
                    if (p*p-1)*(r*r+sum(k*k for d,k in I))<s*v*v:
                        continue
                    for U in entries(I,p,s*u,b,s*(r*u-v)):
                        for L in entries(I,p,l,a,r*(l+p)):
                            seen.add((s,u,l,tuple(sorted(zip(I,U,L)))))
                            mult = Counter(zip(I,U,L))
                            assert any(n*x%s for (_,x,_),n in mult.items())
    print(m,t,p,'sublists',len(cases),'before orbits',len(seen),'after',0)
    for s,u,l,z in sorted(seen):
        print(s,u,l,z)

if __name__=='__main__':
    check(2205,1,5,-20)
    check(2205,-1,5,20)
    check(1575,-1,7,-28)

