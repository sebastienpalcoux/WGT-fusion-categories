"""Simultaneous lower bounds except when both sparse powers are high."""
from math import prod, gcd
from functools import lru_cache
from powers78 import exponents

cases=(
    (5,2,11,{7:1}),(5,2,11,{7:2}),(5,1,13,{7:2}),
    (7,2,13,{5:1}),(7,2,0,{5:1,17:1}),(7,1,19,{5:1}),
    (11,1,0,{7:1,13:1}),(11,1,0,{7:2,13:1}),
    (5,1,0,{7:1,11:1,13:1}),(7,1,11,{5:1,13:1}),
    (7,1,13,{5:1,11:1}),(7,1,0,{5:1,11:1,17:1}),
    (11,1,17,{5:1,7:1}),
)
def threshold(r):
    d=2
    while r**d<=300000000:d+=1
    return 2*d-1

@lru_cache(None)
def coeff(p,n,g):
    if n==1:return (1,)
    assert n==2
    if p==5:return (2,)
    if g==50:return tuple(1+p**a for a in range(0,50,2))+(1,)
    return tuple(1+p**a for a in range(0,g-2,2))

def solve(p,n,q,nq,J):
    index,order=exponents(p)
    K=prod(J)
    assert K<=1001 and min(J)<=7 and max(p,q)<=19
    choices=range(3,threshold(q),2)if q else (0,)
    assert max(choices)<=25
    least=order
    small=set()
    j=J[min(J)]
    t=(min(J)-1)//j-1
    assert t<=5 and j in (1,2)
    assert (2*3**111*19**(49+25)*1001)**5<2**3000
    for x,y in ((2,3),(3,2)):
        u=index(y);d=gcd(u,order);T=order//d
        inverse=-pow(u//d,-1,T)
        assert T>2**80
        for h in choices:
            Q=q**h
            prev=[(f,s,x**f*K*Q*s)for s in (1,-1)for f in range(2,112)]
            Z=[index(s*K*Q)+f*index(x)for f,s,w in prev]
            for c in coeff(p,n,50):
                a=index(c)
                least=min([least]+[((a+z)//d*inverse)%T for z in Z if (a+z)%d==0])
            for g in range(3,50,2):
                P=p**g
                tab=ytable(y,P)
                for c in coeff(p,n,g):
                    v=pow(c,-1,P)
                    for f,s,w in prev:
                        a=v*pow(w,-1,P)%P
                        for e in tab.get(a,()):
                            if y**e>=(j*abs(w)*P)**t:break
                            M=w*P*y**e
                            if q and pow(M//Q,-1,Q) not in coeff(q,nq,h):continue
                            if any((M//r*i-1)%r for r,i in J.items()):continue
                            small.add((f if x==2 else e,e if x==2 else f,s,g,h))
    return sorted(small),least

@lru_cache(None)
def ytable(y,P):
    v=y
    out={}
    for e in range(2,3000):
        v=v*y%P
        out.setdefault(v,[]).append(e)
    return out

def verify():
    if not __debug__:raise RuntimeError("Enable assertions")
    for p,n,q,J in cases:
        rows,least=solve(p,n,q,1,J)
        if q:
            rows2,m=solve(q,1,p,n,J)
            least=min(least,m)
            rows=sorted(set(rows)|{(a,b,s,h,g) for a,b,s,g,h in rows2})
        print((p,n,q,J),rows,least,flush=True)
        assert least>2**80
        if q:
            assert not rows
            continue
        for a,b,s,g,h in rows:
            if J=={5:1,17:1}:
                assert (a>=112 and b>=86) or (a,b) in ((82,14),(94,38),(106,62))
            elif J=={7:1,11:1,13:1}:
                assert a>=65 and b>=55
            elif J=={5:1,11:1,17:1}:
                assert a>=112 and b>=97
            else:
                assert p==11 and a>=112 and b>=65
if __name__=='__main__':verify()
