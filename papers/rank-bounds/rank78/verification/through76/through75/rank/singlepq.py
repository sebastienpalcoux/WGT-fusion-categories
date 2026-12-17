"""A packet and a prime with one active label per phase."""
from itertools import product
from math import gcd
from collections import defaultdict

def initial(p,q,n):
    L=16*(27 if n%18==0 else 9)*gcd(2**n-1,3**n-1,q**n-1)
    if pow(2,n,q)==pow(3,n,q)==1:L*=q
    assert all((t**(u+n)-t**u)%L==0 for t,u in ((2,4),(3,3 if n%18==0 else 2),(q,1)))
    assert pow(3,n,p)==pow(q,n,p)==1
    E=defaultdict(list)
    for i,w,s in product(range(1,n+4),range(1,n+2),(-1,1)):
        if (i<4 and 2*p*2**i<=q*q) or (w<2 and 2*p*3**w<=q*q):continue
        E[s*2**(i+1)*3**w*p%L].append((s,i,w))
    threes=[(s*3**b,b,s)for b,s in product(range(1,n+2),(-1,1))]
    out=[]
    for a in range(2,n+2):
        P=q**(2*a-1)
        A=p*P
        if A%3==1:A=-A
        C=[(z*p*q**(a-1)%L,v,t) for z,v,t in threes if L%q or abs((z*p+q//2)%q-q//2)**2<q+1]
        for y,u,s in threes:
            if (y*P+1)%p or (u<2 and 2*3**u<=p):continue
            H=-(1+A+y*P)%L
            for x,v,t in C:
                hit=E.get((H-x)%L)
                if hit:
                    for row in hit:
                        out.append((a,s,u,t,v,*row))
    return out
def lift(p,q,R,n):
    b=3 if n%18==0 else 2
    L=16*3**b*gcd(2**n-1,3**n-1,q**n-1)
    if pow(2,n,q)==pow(3,n,q)==1:L*=q
    assert n%60==0 and all((t**(u+n)-t**u)%L==0 for t,u in ((2,4),(3,b),(q,1)))
    def choices(i,lo,hi):
        return (i,) if i<lo else range(i,n+hi,60)
    z=[]
    for a,s,u,t,v,e,i,w in R:
        E={e*p*2**(I+1)*3**W%L for I,W in product(choices(i,4,4),choices(w,2,3)) if W>=b or 2*p*3**W>q*q}
        hit=False
        for A,V in product(choices(a,2,2),choices(v,2,3)):
            P=q**(2*A-1)
            D=p*P
            if D%3==1:D=-D
            if not L%q and abs((p*3**V+q//2)%q-q//2)**2>=q+1:continue
            C=t*p*3**V*q**(A-1)
            if any(-(1+D+s*P*3**U+C)%L in E for U in choices(u,2,3)):
                hit=True
                break
        if hit:z.append((a,s,u,t,v,e,i,w))
    return z

def verify():
    counts=[]
    for p in (5,7):
        for q in (11,13,17,19,23,29,31):
            rows=initial(p,q,60)
            x=lift(p,q,rows,180)
            counts.append((len(rows),len(x)))
            if x:
                assert (p,q) in ((5,29),(7,23))
                assert not lift(p,q,x,660 if q==23 else 420)
    assert counts==[(3,0),(4,0),(1,0),(0,0),(6,0),(8,3),(1,0),
                    (3,0),(4,0),(1,0),(0,0),(10,2),(6,0),(3,0)]
    print("One packet and single phases",counts,"survivors 0")
if __name__=='__main__':
    verify()
