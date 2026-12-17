"""Necessary integer tests for the fresh-prime family at 216000 squared.
Requires Python 3.10+ with assertions. No numerical bound on v_p.
"""
from collections import Counter,namedtuple
from itertools import product
from math import gcd,isqrt,lcm

if not __debug__:
    raise RuntimeError('Assertions are required.')

Orbit=namedtuple('Orbit','n w m h k d')

def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))

def options(p,e,z):
    # All possible proper p-free joint orbits in the neutral part of P_3.
    for n in range(1,(z*z-1+z)//2+1):
        if (p-1)%n:continue
        for w in (1,2,3,6,9,18,27,54,81,162,243):
            m=n*w
            if m>=z*z:break
            for h in (1,3):
                if m*h*h>=z*z:break
                for k in range(h,isqrt((z*z-1)//m)+1,h):
                    if k//h%3==0:continue
                    for i,j in product(range(7),range(4)):
                        x,y=2**i,5**j
                        if n*h*min(x,y)<p-1:continue
                        assert x>1 and y>1 and k%5
                        yield Orbit(n,w,m,h,k,h*x*y)

def multisets(C,z,e,room,budget,low=0,mx=1,i=0):
    for j in range(i,len(C)):
        u=C[j]
        cost=u.m*u.k*u.k
        if cost>room:continue
        b=budget-(u.n if u.h==1 and u.w%3 else 0)
        if b<0:continue
        a=low+(u.m if u.h==1 else 0)
        H=max(mx,u.h)
        if a>=3**e//(H*H):continue
        yield (u,)
        for L in multisets(C,z,e,room-cost,b,a,H,j):
            yield (u,)+L


def compression(p,L,z,c):
    # Sign the label coordinates so their vacuum entries are positive.
    g=gcd(*(u.d for u in L))
    gi=pow(g,-1,p)
    E=sum(u.m*u.k*u.k for u in L)
    radius=isqrt(z*z-1-E)
    cap=z*z
    for sign in (1,-1):
        q=tuple((u.d if (u.d-sign*u.k)%(3*u.h)==0 else -u.d)//g for u in L)
        S=sum(u.m*x*x for u,x in zip(L,q))
        P=sum(u.m*u.k*x for u,x in zip(L,q))
        J=gcd(*(u.m*x for u,x in zip(L,q)))
        exact=all(4*cap*S<u.m*p*p for u in L)
        if P*P>cap*S:continue
        for a in range(-radius+(radius+sign)%3,radius+1,3):
            lam=(a+g*P)%p
            K=cap-E-a*a
            D=cap*S-P*P
            T=a*P
            v=[]
            for u,x in zip(L,q):
                y=(lam*x-gi*u.k+p//2)%p-p//2
                D-=u.m*y*y
                if D<0:break
                if 4*cap*S<u.m*p*p:
                    if (y+c*x-u.k*g*S)%(3*u.h) or u.m*(y+c*x)%J:break
                v.append(y)
                T+=u.m*u.k*y
            else:
                if exact and K*D<T*T:continue
                yield a+c,q,g,S,J,K,D,v,T,exact

def witnesses(p,A,L,q,g,S,J,K,D,v,T,exact):
    for k in range(1,isqrt(K)+1):
        h=3 if k%3==0 else 1
        if k%(3*h)==0:continue
        b=(-k*pow(g,-1,p))%p

        for y in range(b-p*((b+isqrt(D))//p),isqrt(D)+1,p):
            if (y-k*g*S)%(3*h):continue
            r=J//gcd(J,y)
            U=K-r*k*k
            V=D-r*y*y
            if min(U,V)<0:continue
            if exact and U*V<(T+r*k*y)**2:continue
            yield k,h,y,r

def sum_options(z,A,m,k,h,u,d,shift):
    # Entries of the shifted row sum, and its weighted transpose.
    n=u.m
    top=isqrt(min(z*z-m*k*k,z*z-n*u.k*u.k)*n//m)
    step=n//gcd(m,n)
    for y in range(-(top//step)*step,top+1,step):
        if (y+shift-k*n*d)%(3*h)==0 and (m*y//n+shift-u.k*m*A*k)%(3*u.h)==0:
            yield y

def possible(p,L,z,c,A,q,g,S,J,K,D,v,T,exact):
    # Solve each row independently. For each value of the inner product
    # retain the smallest squared cost scaled by the common denominator.
    Z=lcm(*(u.m for u in L))
    for i,u in enumerate(L):
        costs={0:0}
        Q=Z*(z*z-u.m*u.k*u.k)
        for j,(w,x) in enumerate(zip(L,q)):
            nxt={}
            for y in sum_options(z,A,u.m,u.k,u.h,w,x*g,c if i==j else 0):
                off=x*y
                fee=(Z//w.m)*u.m*y*y
                for t,r in costs.items():
                    if fee+r<nxt.get(off+t,Q+1):nxt[off+t]=fee+r
            costs=nxt
            if not costs:return False
        if not any((t-v[i])%p==0 for t in costs):return False
    return True


def outside(L,z,W,A,q,g,S,J,K,D,v,T,exact):
    for k,h,y,r in W:
        for m in range(r,min(K//(k*k),D//(y*y))+1,r):
            opts=[sum_options(z,A,m,k,h,u,x*g,0) for u,x in zip(L,q)]
            if any(sum(x*b for x,b in zip(q,row))==y for row in product(*opts)):
                return True
    return False

def verify(e,z,c,lower=1601):
    total=Counter()
    for p in range(lower+1,64*((z*z-1+z)//2)+2):
        if not prime(p):continue
        total['primes']+=1
        J=sorted(options(p,e,z),key=lambda u:-u.m*u.k*u.k)
        total['orbits']+=len(J)
        for L in multisets(J,z,e,z*z-2,(z*z-1+z)//2):
            total['lists']+=1
            for R in compression(p,L,z,c):
                total['compressed']+=1
                A,*rest=R
                W=list(witnesses(p,A,L,*rest))
                if not W:continue
                total['witness']+=1
                if not possible(p,L,z,c,*R):continue
                total['internal']+=1
                if outside(L,z,W,*R):
                    raise AssertionError((p,L,R,W))
    total['remaining']=0
    print(e,total,flush=True)
    return total

if __name__=='__main__':
    verify(5,9,0)
    verify(6,18,9)

