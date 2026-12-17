"""Odd triple at single active 11 and 13, with optional factors of 35."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd

@cache
def modulus(n):
    h=(2 if n<180 else 3,1,1)
    L={12:65520,60:1362881520,180:520251399748080}[n]
    assert all(pow(p,n+a,L)==pow(p,a,L) for p,a in zip((3,11,13),h))
    return h,L

def stage(n,old,prev):
    H,L=modulus(n)
    if old:
        G,M=modulus(old)
        assert n%old==L%M==0 and all(g<=h for g,h in zip(G,H))
    @cache
    def power(p,x,m=1):return pow(p,(x if m==1 else 2*x+1),L)
    def exponents(v,k):
        if not old:return range(1,n+H[k])
        return (v,) if v<G[k] else range(v,n+H[k],old)
    def modes(a):return (1,2) if not old else (a,)
    def constants(x):return (1,-1,5,-5,7,-7,35,-35) if not old else (x,)
    @cache
    def choices(p,x,r,c,f):
        t={}
        for m,e in product(modes(r),exponents(c,0)):
            v=power(p,x,m)*power(3,e)%L
            for u in constants(f):
                if m==1 and u%7:continue
                t.setdefault(v*u%L,[]).append((m,e,u))
        return t
    rows=set()
    seeds=prev if old else [(0,)*11]
    for A,B,I,J,C,K,U,D,T,V,E in seeds:
        for a,b in product(exponents(A,1),exponents(B,2)):
            Y=choices(13,b,K,U,D)
            Z=choices(11,a,T,V,E)
            for i,j,c in product(modes(I),modes(J),constants(C)):
                if (i==1 or j==1) and c%7:continue
                x=power(11,a,i)*power(13,b,j)*c%L
                for y,Ys in Y.items():
                    z=(-1-x-y)%L
                    if z not in Z:continue
                    for (k,u,d),(t,v,e) in product(Ys,Z[z]):
                        if gcd(c,d,e)!=1:continue
                        rows.add((a,b,i,j,c,k,u,d,t,v,e))
    print('Period',n,'thresholds',H,'modulus',L,'records',len(rows))
    choices.cache_clear()
    power.cache_clear()
    return rows

def verify():
    old=0
    prev=None
    for n,count in ((12,2176),(60,136),(180,9)):
        prev=stage(n,old,prev)
        assert len(prev)==count
        old=n
    for a,b,i,j,c,k,u,d,t,v,e in sorted(prev):
        assert (u<3 and 2*abs(d)*3**u<=11**(a+1)) or (
                v<3 and 2*abs(e)*3**v<=13**(b+1))
    print('All nine records fail the avoidance gcd test.')
    w=F(1,64)
    R=F(1,10**8)+F(4,16)+F(1,5)+F(2,7)+52*w-1
    c=lambda b:w-F(1,b*b)
    assert R<34*c(121)+4*c(20)+2*c(6)
    print('Excess cost with two sparse digits at either prime',34*c(121)+4*c(20)+2*c(6)-R)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    verify()
