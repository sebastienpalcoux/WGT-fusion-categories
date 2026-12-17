#!/usr/bin/env python3
"""Neutral degree 72 at ordinary dimension 108000 squared."""
from itertools import product, combinations_with_replacement
from collections import Counter, defaultdict
from functools import lru_cache
from math import isqrt,gcd
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def sq(x):
    return sum(a*a for a in x)
def two(n):
    return n&-n


def signs(m,s,e):
    """Signs normalized on the first column of the orbit under study.
    S and T record proper odd positions at twists 1 and -1,
    U one half of those at nonreal twists.
    If e=True the nonzero negative entries are on even degrees.
    """
    if s==3:
        S=((1,1,1),(1,-1,-1),(-1,1,-1))[:m]
        if e:T=tuple(tuple(2*int(i==j)for j in range(m))for i in range(m))
        else:T=((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1))[:m]
        yield S,T,((),)*m
    if s==1 and not e:
        for v in product((1,-1),repeat=m-1):
            S=((1,),)+tuple((i,)for i in v)
            for TT in product(tuple(product((1,-1),repeat=2)),repeat=m-1):
                T=((1,1),)+TT
                if any(dot(T[i],T[j])!=1+dot(S[i],S[j])
                      for i in range(m)for j in range(i)):continue
                for UU in product(tuple(product((1,-1),repeat=2)),repeat=m-1):
                    U=((1,1),)+UU
                    if any(dot(U[i],U[j])!=-1-dot(S[i],S[j])
                          for i in range(m)for j in range(i)):continue
                    yield S,T,U
def signedvac(M):
    """Signed odd vacuum entries. Each square costs at least one."""
    for a in product(*(tuple(x for x in range(-23,24,2)if not (x+sum(col))%5)
                   for col in zip(*M))):
        if len(M)>1 or tuple(sorted(a))==a:yield a
def image(B,x):
    return tuple(dot(r,x)for r in B)
def configurations(m,s,e):
    a=7-4*m
    for S,T,U in signs(m,s,e):
        Z=defaultdict(list)
        for z in signedvac(U):Z[image(U,z)].append(z)
        W=defaultdict(list)
        for y in ([(8,)*m]if e else signedvac(T)):W[image(T,y)].append(y)
        for b in product(range(-22,23,10),repeat=m):
            for x in signedvac(S):
                rho=tuple(-a-16+2*w+t for w,t in zip(b,image(S,x)))
                r=tuple(t+32 for t in rho);g=tuple(-t-16 for t in rho)
                if r not in W or g not in Z:continue
                vN=sq(b)+sq(x)+a*a+64*m
                for y,z in product(W[r],Z[g]):
                    l=512+16*a-vN-sq(z)
                    j=512-16*a-sq(y)-sq(z)
                    if min(l,j)<0 or l%100 or j%100:continue
                    yield S,T,U,b,x,y,z,l//100,j//100

def Rdeg(b):
    for u in (5,25,125):
        x=b*u
        yield x if x%3==2 else -x
def odddeg(x):
    return tuple(t*3**i*5**j for i in range(1,4 if x%5==0 else 3)
                 for j in range(1,4)for t in (1,-1))
@lru_cache(None)
def stores(M,div):
    L=defaultdict(list)
    for y in product(*(odddeg(i)for i in div)):L[image(M,y)].append(y)
    return L
@lru_cache(None)
def half_stores(M,div):
    L=defaultdict(list)
    for z,v in stores(M,div).items():
        for y in v:L[tuple(x%576 for x in z)].append((y,z))
    return L
def div(x):return tuple(int(t%5!=0)for t in x)
@lru_cache(None)
def degrees(e,S,T,U,b,dx,dy,dz):
    ans=[]
    neg=None if e else stores(T,dy)
    nr=half_stores(U,dz)
    for r in product(*(Rdeg(h)for h in b)):
        for ss,vals in stores(S,dx).items():
            en=tuple(143+2*v+w for v,w in zip(r,ss))
            w=tuple(i-288 for i in en)
            g=tuple((144-i)%576 for i in en)
            if g not in nr:continue
            if e:
                if any(x not in (-144,-720,-3600,-18000)for x in w):continue
                Ys=[tuple(x//2 for x in w)]
            else:
                if w not in neg:continue
                Ys=neg[w]
            for t,u,(j,q)in product(vals,Ys,nr[g]):
                k=tuple((v+h-144)//576 for v,h in zip(en,q))
                ans.append((r,t,u,j,k))
    return ans
def possibilities(m,s,e):
    for S,T,U,b,x,y,z,n,l in configurations(m,s,e):
        opts=degrees(e,S,T,U,tuple(map(two,b)),div(x),div(y),div(z))
        for r,t,u,j,k in opts:
            if m==1 and any((w[i],d[i])<(w[i-1],d[i-1])for w,d in ((x,t),(y,u),(z,j))for i in range(1,len(w))):continue
            yield S,T,U,b,x,y,z,n,l,r,t,u,j,k

qvals=tuple(t*3**i*5**j for i in range(4)for j in range(3)for t in (1,-1))
@lru_cache(None)
def extras(n,half=False):
    data=defaultdict(lambda:defaultdict(list))
    for y in combinations_with_replacement(qvals,n):
        j=sum(y)%128 if half else sum(y)
        data[j][sq(y)%(128 if half else 256)].append(y)
    return data

def fullrows(m,s,e,count):
    a=7-4*m
    for S,T,U,b,x,y,z,n,l,r,t,u,j,k in possibilities(m,s,e):
        count['pair']+=1
        V=a-576*m+dot(b,r)+dot(x,t)
        A=dot(y,u);W=dot(z,j)
        L=1+72**2*m+sq(r)+sq(t)
        M=sq(u);J=sq(j)
        if (V-A-32)%100 or (V+W-16)%4:continue
        shift=(V-A-32)//100
        j0=(4-(V+W)//4)*pow(25,-1,128)%128
        for p in range(min(n,l)+1):
            H=extras(n-p);I=extras(l-p);G=extras(p,True)
            for i,isets in H.items():
                aa=i+shift
                if aa not in I:continue
                jj=(j0-i)%128
                if jj not in G:continue
                for vN,SN in isets.items():
                    for vA,SA in I[aa].items():
                        l0=L+100*vN;l1=M+100*vA
                        if (l0-l1)%32 or (l0+l1+2*J)%8:continue
                        j1=(-(l0+l1+2*J)//8*pow(25,-1,128))%128
                        if j1 not in G[jj]:continue
                        for B,E,F in product(SN,SA,G[jj][j1]):
                            c=(V+W+100*i+100*sum(F)-16)//512
                            assert 512*c==V+W+100*i+100*sum(F)-16
                            NN=L+100*sq(B);AA=M+100*sq(E);RR=J+100*sq(F)
                            assert (NN+AA+2*RR)%1024==0 and (NN-AA)%32==0
                            count['moment']+=1
                            rem=(NN+AA+2*RR)//1024-c*c-81*sq(k)
                            if rem<0 or rem%25:continue
                            target=tuple(9+c-18*ki for ki in k)+(1-a*c+72*sum(k),(NN-AA)//32-c-648*sum(k))
                            if any(h%5 for h in target):continue
                            rows=[]
                            for i0,(b0,r0)in enumerate(zip(b,r)):
                                unit=tuple(2*int(i0==u0)for u0 in range(m))
                                rows.append((unit+(b0,r0),abs(r0)//two(b0)//5))
                            for x0,t0,col in zip(x,t,zip(*S)):rows.append((col+(x0,t0),abs(t0)//5))
                            # Expand a cost four as four cost ones except when
                            # solving for the supplementary neutral entries.
                            options=[tuple((1,h)for h in B)]
                            if len(B)==4 and B[0]==B[-1]:options.append(((2,B[0]),))
                            for opt in options:
                                add=[((0,)*m+(10*h,10*h*f),abs(f))for h,f in opt]
                                count['systems']+=1
                                yield rem//25,tuple(z0//5 for z0 in target),rows+add,(S,T,U,b,x,y,z,r,t,u,j,k,c,B,E,F)
def detail():
    for m in (1,2,3):
        for s,e in ((1,False),(3,True),(3,False)):
            defs=list(configurations(m,s,e))
            print(m,s,e,'vac',len(defs), 'extra',max((v[-2]for v in defs),default=0),max((v[-1]for v in defs),default=0),flush=True)
            print('counts',sum(1 for _ in possibilities(m,s,e)),flush=True)


def feasible(rem,target,columns):
    """Solve linear equations and a sum of squares with divisibility."""
    cols=sorted(columns,key=lambda u:u[1])
    n=len(cols)
    A=[list(r)+[v]for r,v in zip(zip(*(c for c,h in cols)),target)]
    piv=[];free=[]
    for j in range(n):
        k=len(piv)
        t=next((i for i in range(k,len(A))if A[i][j]),None)
        if t is None:free.append(j);continue
        A[k],A[t]=A[t],A[k]
        a=A[k]
        for i,r in enumerate(A):
            if i==k or not r[j]:continue
            v=[a[j]*x-r[j]*y for x,y in zip(r,a)]
            g=gcd(*v)
            A[i]=[z//g for z in v]if g>1 else v
        piv.append(j)
    if any(r[-1]for r in A[len(piv):]):return False
    W=A[:len(piv)]
    factors=[a[j]for j,a in zip(piv,W)]
    h=[cols[j][1]for j in piv]
    def rec(k,r,b):
        if k==0:
            if any(t%(c*d)for t,c,d in zip(b,factors,h)):return False
            return sum((t//c)**2 for t,c in zip(b,factors))==r
        j=free[k-1];m=cols[j][1]
        q=isqrt(r)//m
        for x in range(-q*m,q*m+1,m):
            if rec(k-1,r-x*x,[u-x*a[j]for u,a in zip(b,W)]):return True
        return False
    return rec(len(free),rem,[a[-1]for a in W])
def run():
    for m in range(1,4):
        for s,e in ((1,False),(3,True),(3,False)):
            C=Counter()
            C['vac']=sum(1 for _ in configurations(m,s,e))
            for R,t,V,d in fullrows(m,s,e,C):
                if feasible(R,t,V):
                    C['left']+=1
                    if C['left']<=2:print('remaining',d,flush=True)
            print(m,s,e,*[C[h]for h in ['vac','pair','moment','systems','left']],flush=True)
if __name__=='__main__':run()
