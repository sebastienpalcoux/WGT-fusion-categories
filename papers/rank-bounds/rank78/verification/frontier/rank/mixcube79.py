"""Sparse seven of exponent three with eleven a packet of index one."""
if not __debug__: raise RuntimeError("Enable assertions")
from collections import defaultdict
from itertools import combinations, product
from math import gcd

C = [s*7**i*d for s in (-1,1) for i in (0,1,3) for d in (1,5,11,55)]
def center(n,p):
    return (n+p//2)%p-p//2
def support(b,c):
    return (b>0)+(c%5==0)+(c%7==0)+(c%11==0)>=2

def triple():
    D=set()
    for c in C:
        u=1
        while u<=(1+55*343)**2:
            d=c*u
            if (support(u>1,c) and abs(d)>=324 and abs(center(d,343))<=19
                    and abs(center(d,11))<=2):
                D.add(d)
            u*=3
    T=[(x,y,-1-x-y) for x,y in product(D,repeat=2) if -1-x-y in D]
    print('odd degrees', len(D), 'triples', len(T))
    assert not T

def signed():
    L=16*9*gcd(2**60-1,3**60-1)
    assert L%11==0 and pow(2,64,L)==16 and pow(3,62,L)==9
    def terms(odd):
        for a,b,c in product((0,) if odd else range(1,64),range(62),C):
            if not support(b,c):continue
            z=c*2**a*3**b
            k=center(-z,11)
            if abs(k)>2:continue
            if a<4 and b<2 and (abs(z)<324 or abs(center(z,343))>19):continue
            yield z%L,(a,b,c),k
    def pair(x,y):
        a,b,c=x
        u,v,w=y
        if gcd(c,w)==1 and min(a,u)==min(b,v)==0:return False
        if min(a,u)>=4 or min(b,v)>=2:return True
        g=gcd(c,w)*2**min(a,u)*3**min(b,v)
        if c%11 and w%11 and 2*g<=11:return False
        if c%343 and w%343 and 2*g<=(343 if c%7 and w%7 else 49):return False
        return True
    O=defaultdict(list)
    for b,br,bk in terms(True):O[b].append((br,bk))
    F=defaultdict(list)
    E=list(terms(False))
    for f,fr,fk in E:F[f].append((fr,fk))
    E0=[t for t in E if not t[1][1]]
    n=m=0
    for a,ar,ak in terms(True):
        for e,er,ek in E0 if ar[1] else E:
            f=(-1-a-e)%L
            for fr,fk in F.get(f,()):
                if ak+ek+fk!=1:continue
                if not(pair(ar,er) and pair(ar,fr) and pair(er,fr)):continue
                n+=1
                for b,xs in O.items():
                    c=(f-e-b)%L
                    if c not in O:continue
                    for (br,bk),(cr,ck) in product(xs,O[c]):
                        if bk+ck+ek-fk:continue
                        if bk*bk+ck*ck+ek*ek+fk*fk+ak*ak>10:continue
                        if not all(pair(x,y) for x,y in combinations((ar,br,cr,er,fr),2)):continue
                        m+=1
    print('modulus',L,'first equation',n,'both equations',m)
    assert not m

if __name__=='__main__':
    triple()
    signed()
