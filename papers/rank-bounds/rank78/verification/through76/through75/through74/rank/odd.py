#!/usr/bin/env python3
"""Odd square dimension in the rank manuscript. Use python3 odd.py.
All weights, endpoints and residue tests are exact. The calculation
uses only the standard library. No external data files are required.
"""
if not __debug__: raise ValueError('run with assertions enabled')

# Signed degree equation at eleven, including the case in which
# the moving degree has no factor three.
from math import gcd,lcm
from itertools import product
def vals(d):
    k=(-2*d+5)%11-5
    return k
def lift(p,L,n,h0):
    def exp(a,i):
        return [i] if i and i<h0[a] else range(i or 1,n+h[a],L or 1)
    out=[]
    r,s=(5,7) if p==5 else (7,5)
    def rows(u,v,j,k,m):
        A=[]
        for i in exp(u,j):
            for t in exp(v,k):
                w=pow(u,i,mod)*pow(v,t,mod)%mod
                y=vals(w)
                if abs(y)==m:A.append((y*w%mod,i,t))
        return A
    for x in poss[p]:
        X=rows(5,7,x[0],x[1],2 if p else 1)
        Y=rows(3,r,x[2],x[3],1 if p else 2)
        Z=rows(3,s,x[4],x[5],2)
        D={}
        for w,i,t in Z:D.setdefault(w,[]).append((i,t))
        for a,b in product(X,Y):
            for i,t in D.get((1-a[0]-b[0])%mod,()):
                out.append((*a[1:],*b[1:],i,t))
    return out
poss={p:[(0,)*6] for p in [5,7,0]}
L=0;h={3:1,5:1,7:1}
for n in [60,120,360]:
    h0=h
    h={}
    for p in [3,5,7]:
        q=n;h[p]=1
        while q%p==0:
            h[p]+=1;q//=p
    mod=gcd(*(p**n-1 for p in [3,5,7]))*3**h[3]*5**h[5]*7**h[7]
    assert all(pow(b,n,mod//b**h[b])==1 for b in (3,5,7))
    for p in [5,7,0]:
        poss[p]=lift(p,L,n,h0)
    print("Eleven, period",n,"lift sizes", [len(poss[p]) for p in [5,7,0]])
    L=n
    if not any(poss.values()):break


assert not any(poss.values())

# Rank and weight constraints. V is the set of non-packet primes.
from math import ceil,gcd
from itertools import product,combinations
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
def primes(u):
    return tuple(p for p in range(5,u+1,2) if all(p%i for i in range(2,p)))
def c2(x):return max(2,2*ceil(x/2))
@lru_cache(None)
def cost(m,p):
    s=F(m,81)
    return c2((12*p*s-7*p+5)/(p+1)),c2(9*(3*p*s-p+2)/(p+1))
def reserve(m,T,J):
    k=len(T)
    S=T
    if J and k in (3,4):S=tuple(t for t in T if t!=J[0])
    I,D=map(list,zip(*(cost(m,p) for p in S)))
    r=len(S)
    if r==2:
        z=sum(D)
    elif r==3:
        z=min(sum(I),c2(F(sum(D),2)))
        for j in range(3):
            z=min(z,D[j]+2+max(I[a] for a in range(3) if a!=j),sum(D)-D[j]+2)
    else:z=max(max(I),c2(F(sum(I),r-1)))
    return z
def tuples(R,prev=(),primeset=None):
    if len(prev)>=2:yield prev
    if primeset is None:primeset=primes(R//2+1)
    for j,t in enumerate(primeset):
        if 2*(t-1)>R:break
        yield from tuples(R-2*(t-1),prev+(t,),primeset[j+1:])
def jp(t):
    return [j for j in range(2,1+(t-1)//3,2) if (t-1)%j==0 and (t-j)%gcd(8,2*j)==1 and t-j>=1+4*j]
# (t−j) must be at least 1+4j by four singleton positions
def rough(R):
    total=Counter();best={};ns=Counter();leaves=[]
    for T in tuples(R-1):
        k=len(T)
        for val in product(*[[0]+jp(p) for p in T]):
            J=tuple(p for p,j in zip(T,val) if j)
            if J and k==2 or len(J)>1 and k==3:continue
            if T==(5,7,11) and J:continue
            V=tuple(p for p in T if p not in J)
            N=sum(t*j if j else 2*(t-1) for t,j in zip(T,val))
            K=sum(F(j,t) for t,j in zip(T,val))
      # 0 all isolated; 1 mix with three; 2 mix only among V
            for f in range(min(3,len(V)+1)):
                bonus=0 if f==0 else 14*(V[0]-1) if f==1 else 2*(V[0]-1)*(V[1]-1)
                h=R-1-N-bonus
                if h<0:continue
                d=3 if f==1 else 5
                U=K+sum(F(2*(p-1),(d*p)**2) for p in V)+F(bonus,(5*d)**2)
                B=15 if f==1 else 25
                if not f:B=25
                S=T if not J or k>4 else tuple(p for p in T if p!=J[0])
                D=min([25]+[p for p in S if p>=11])
                for m in range(0,min(76,h)+1,2):
                    s=F(m,81)
                    if s+K>=1:continue
                    z=reserve(m,T,J)
                    q=h-z-m
                    if q<0:continue
                    x=U+s+F(q,B**2)+(1-s)/D**2
                    if f!=1 and m<=62 and q>=2:x+=2*(F(1,225)-F(1,625))
                    total[k,f]+=1
                    best[k,f]=max(best.get((k,f),(0,)),(x,T,J,m,z,q))
                    if x>=1:
                        ns[k,f]+=1
                        leaves.append((T,val,f,m,z,q))
    print("Initial counts", sorted(total.items()))
    print("Remaining counts",sorted(ns.items()))
    return leaves

# The single remaining kind of edge.

def mixed(Q):
    T,val,f,m,z,q=Q
    assert f==1 and T[0]==5 and val[0]==0 and q<=28
    V=tuple(p for p,j in zip(T,val) if not j)
    assert len(V)>=1
    # A triple or two edges cannot fit the nonreserved rank allowance.
    assert q<96 and q<2*4*6-2*6
    # For the mixed prime >=7 we have one exceptional rough substitution.
    if len(V)>1 and 14*(V[1]-1)<=56+q:
        assert T==(5,7) and m==46 and q==28
        assert F(46,81)+F(96,441)+F(8,625)+F(1,625)<1
    U=F(m,81)+sum(F(j,t) if j else F(2*(t-1),t**4)
    for j,t in zip(val[1:],T[1:]))+(1-F(m,81))/625
    for n in range(8,9+q//8):
        h=q-8*(n-8)
        if n==8:y=8*F(16,3*225)
        if n==9:
            if h>=20:y=F(72,225)
            elif m>=58:
                assert F(m,81)+F(64,225)>1
                y=8*max(F(7,225)+F(2,75**2),F(6,225)+F(3,625))
            else:
                y=8*(F(8,225)+F(1,3**2*625**2))
        if n==10:y=8*(F(9,225)+F(1,625))
        if n==11:y=8*(F(9,225)+F(2,625))
        assert n<=11
        x=U+y+F(h,225)
        assert x<1,(Q,n,h,x)


# The isolated-prime vacuum identity.
from itertools import combinations_with_replacement as cwr
from math import prod
@lru_cache(None)
def opts(p,n,cap):
    out=[]
    for e in cwr(range(2,cap+1),n):
        lo=sum((F(2,p**(2*i-1)) for i in e if i<cap),F(0))
        hi=lo+F(2*e.count(cap),p**(2*cap-1))
        M=p**cap if cap in e else lo.denominator
        if n<p:M=p**(2*max(e)-1)
        out.append((lo,hi,(n-1)*2*(p-1),e,M))
    return out
def isolated(Q,last=10,cap=6):
    T,val,f,m,z,q=Q
    assert f==0 and m>0
    K=sum(F(j,t) for j,t in zip(val,T))
    V=[p for p,j in zip(T,val) if not j]
    M0=prod(p for p,j in zip(T,val) if j)
    s=F(m,81)
    def rec(a,b,pr,den,d,rs):
        if 1<a-F(1,9*den):return
        if d==len(V):
            U=b+F(q-rs,625)+(1-s)/121+s
            if m<=62 and q-rs>=2:U+=2*(F(1,225)-F(1,625))
            if U<1:return
            def tern(h,rem,lo,y):
                down=a+lo
                up=b+lo
                if down>1+F(1,9*den):return
                if h>2:
                    if down<=1+F(1,max(9,lo.denominator)*den) and up>=1-F(1,max(9,lo.denominator)*den):
                        raise AssertionError((Q,pr,y,rem,'exact'))
              # if a term of order h or higher occurs
                    E=F(1,den*3**h)
                    if not rem or up+F(6*rem,9**h)<1-E or down>1+E:return
                if h==last:
                    raise AssertionError((Q,pr,y,rem,'tail'))
                for j in range(14 if h==2 else rem+1):
                    tern(h+1,rem-(j if h>2 else 0),lo+F(6*j,9**h),y+(j,))
            tern(2,(q-rs)//4,F(0),())
            return
        p=V[d]
        for n in range(1,2+(q-rs)//(2*(p-1))):
            for l,u,c,e,M in opts(p,n,cap):
                rec(a+l,b+u,pr+(e,),den*M,d+1,rs+c)
    rec(K,K,(),M0,0,0)

if __name__=='__main__':
    rows=rough(169)
    for R in rows:
        if R[2]: mixed(R)
        else: isolated(R)
    print("All",len(rows),"remaining substitutions excluded.")
