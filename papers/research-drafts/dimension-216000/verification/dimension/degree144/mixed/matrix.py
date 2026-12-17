"""Dyadic valuations (1,2). Weights m (low), s (high).
B = [A m, 2 F s ; 2 F^t m, 2 R s] in orbit coordinates.
P0 = 32 I + 4 B - B^2 = [Q m, -4 U s; -4 U^t m, 4 D s] (scaled).
"""
from itertools import product, combinations_with_replacement, permutations
from functools import lru_cache
from collections import Counter,defaultdict
from math import isqrt,gcd
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def wt(u,m):return tuple(a*b for a,b in zip(u,m))
def wdot(u,m,v):return sum(a*b*c for a,b,c in zip(u,m,v))
def mul(A,B):return tuple(tuple(dot(row,col) for col in zip(*B))for row in A)
def wmul(A,m,B):return tuple(tuple(wdot(row,m,col)for col in zip(*B))for row in A)
def tr(A):return tuple(zip(*A))
def principal(X,J):return tuple(tuple(X[i][j] for j in J)for i in J)
def psd(X):
 while X:
    a=X[0][0]
    if a<0:return False
    if a==0:
        if any(X[0]):return False
        X=tuple(row[1:] for row in X[1:])
    else:X=tuple(tuple(a*v-row[0]*u for u,v in zip(X[0][1:],row[1:]))for row in X[1:])
 return True
@lru_cache(None)
def weights(maxf,minf=2):
 out=[]
 for f0 in range(minf,maxf+1,2):
    for f1 in range((maxf-f0)//2+1):
     for f2 in range((maxf-f0-2*f1)//4+1):
      for f3 in range((maxf-f0-2*f1-4*f2)//8+1):
       out.append((1,)*f0+(2,)*f1+(4,)*f2+(8,)*f3)
 return out
def shapes(m, maxr=8, minr=1):
 f=sum(m);f0=m.count(1); opts=[]
 for s in (1,2,4):
    cost=f if s==1 else s*f0
    if cost>8:continue
    for d in (0,2):
        if d%s:continue
        opts.append((s,d,-1,0))
        if cost<=4:
            for e in (0,2):
                if e<d:continue
                for c in (2,-2):opts.append((s,d,e,c))
 opts.sort()
 def gen(S,L,orders,idx):
    if len(S)>=minr:yield S,L,orders
    for k in range(idx,len(opts)):
        s,d,e,c=opts[k];w=1+(e>=0)
        if len(S)+w>maxr or f+4*(sum(S)+w*s)>36:continue
        size=len(S)
        R=tuple(r+(0,)*w for r in L)
        R+=((0,)*size+(d//s,)+((c//s,) if w==2 else ()),)
        if w==2:R+=((0,)*size+(c//s,e//s),)
        yield from gen(S+(s,)*w,R,orders+((k,size,w),),k)
 yield from gen((),(),(),0)
@lru_cache(None)
def signs(m,s,edge):
 f0=m.count(1); maxc=8//s-4*edge//s
 L=[]
 spaces=[(1,)] + [(-1,1)]*(f0-1)
 for w in m[f0:]:
    spaces.append((-1,1)if s==1 else (-1,0,1) if s*w<=8 else(0,))
 for x in product(*spaces):
    if wdot(x,m,x)<=maxc:L.append(x)
 return tuple(L)
@lru_cache(None)
def parity(S):
    return tuple((w%2) for w in S)
def frames(m,s,R,orders):
 n=len(m); r=len(s)
 H=tuple(tuple((8//s[i]if i==j else 0)+2*R[i][j]-wdot(R[i],s,R[j])for j in range(r))for i in range(r))
 ch=[signs(m,s[i],any(x for j,x in enumerate(R[i])if j!=i))for i in range(r)]
 if any(not t for t in ch):return
 pred={}
 for (u,i,w),(v,j,y)in zip(orders,orders[1:]):
    if u==v:pred[j]=(i,w)
 # sorted within equal orientations
 for k,i,w in orders:
    if w==2 and R[i][i]==R[i+1][i+1]:pred[i+1]=(i,1)
 idx=range(n)
 def go(F,D):
    j=len(F)
    if j==r:
        yield F,D
        return
    # equal rows classified by their weights and prefixes. Only permute fixed rows after 0, as
    # changing which fixed row is first would also change high signs.
    pairs=[i for i in range(2,n)if m[i-1]==m[i] and all(t[i-1]==t[i]for t in F)]
    same=[i for i in idx if all(t[i]==0 for t in F)]
    if not j:same=list(idx)
    for x in ch[j]:
        if any(x[i]<0 for i in same):continue
        if any(x[i-1]<x[i] for i in pairs):continue
        a=j;bad=False
        for end,(start,w)in pred.items():
            if end+w-1==a and F[start:start+w]<F[end:]+(x,):bad=True;break
        if bad:continue
        z=tuple(H[j][i]-wdot(t,m,x)for i,t in enumerate(F))+(H[j][j]-wdot(x,m,x),)
        if any(u*u>z[-1]*D[i][i]for i,u in enumerate(z[:-1])):continue
        E=tuple(v+(z[i],)for i,v in enumerate(D))+(z,)
        if not psd(E):continue
        yield from go(F+(x,),E)
 yield from go((),())
@lru_cache(None)
def vectors(m,n):
 if not m:
    return ((),)if not n else ()
 out=[]
 u=isqrt(n//m[0])
 for x in range(-u,u+1):
    for y in vectors(m[1:],n-x*x*m[0]):
        out.append((x,)+y)
 return tuple(out)
def uframes(m,s,R,F,D):
 # F,U tall represented by columns
 r=len(s);n=len(m)
 Fu=wmul(R,s,D)
 UU=tuple(tuple(8*x-wdot(D[i],s,D[j])for j,x in enumerate(row)) for i,row in enumerate(D))
 if not psd(UU):return
 opts=[]
 for j in range(r):
    vals=[]
    for u in vectors(m,UU[j][j]):
        if any(wdot(u,m,F[i])!=Fu[i][j]for i in range(r)):continue
        # Every column U is half a row-dot of A with signs, changed by 2F-FsR.
        # For all rows the sum on fixed positions of A is even.
        vals.append(u)
    if not vals:return
    opts.append(vals)
 # For column j, comparing with k, difference of U mod2 constant in rows,
 # known from the odd number of flips among fixed sign rows. Moving m_i=2 can contribute
 # when F_ij is even; allow it at moving rows.
 fixed=[i for i,x in enumerate(m)if x==1]
 FS=tr(wmul(tr(F),s,R))
 def go(U):
    j=len(U)
    if j==r:yield U;return
    pairs=[i for i in range(2,n)if m[i-1]==m[i]and all(t[i-1]==t[i]for t in F+U)]
    same=[i for i in range(n)if all(t[i]==0 for t in F+U)]
    for u in opts[j]:
        if any(u[i-1]<u[i]for i in pairs)or any(u[i]<0 for i in same):continue
        if any(wdot(u,m,v)!=UU[j][i]for i,v in enumerate(U)):continue
        if j:
            mod=sum(w*(p-q) for w,p,q in zip(m,F[j],F[0]))//2
            if any((u[i]-U[0][i]+FS[j][i]-FS[0][i]-mod)%2 for i in fixed):continue
        yield from go(U+(u,))
 yield from go(())
def gen(m,minr=1,maxr=8):
 for s,R,o in shapes(m,maxr,minr):
    for F,D in frames(m,s,R,o):
        for U in uframes(m,s,R,F,D):
            yield s,R,F,D,U

@lru_cache(None)
def rowopts(m,i,b):
 w=m[i];n=len(m)
 if b<0:return ()
 # row projection slack. Use integer halfdiagonal w*Aii-2
 out=[]
 def go(t,z):
    j=len(t)
    if j==n:
        out.append((t,z))
        return
    cost=m[j]*w
    ma=(isqrt(z)+2)//w if j==i else isqrt(z//cost)
    for x in range(-ma,ma+1):
        if x%2==0 and (m[j]==1 or w==1):continue
        rem=z-((w*x-2)**2 if j==i else cost*x*x)
        if rem>=0:go(t+(x,),rem)
 go((),b)
 return tuple(out)
def fill(m,s,R,F,D,U):
 n=len(m);r=len(s)
 Z=tr(F)
 V=tr(U)
 FSF=wmul(Z,s,F)
 FSR=wmul(Z,s,R);FSD=wmul(Z,s,D)
 P=tuple(tuple(2*V[i][j]-2*FSR[i][j]+4*Z[i][j]for j in range(r)) for i in range(n))
 L=[[sum(4*d*d*u for d,u in zip(row,s))*x for x in m]for row in Z]
 opts=[]
 for i in range(n):
    rows=[]
    b=36-L[i][i]
    # full Q has Gram Q/32, requiring Q_ii*32 >= 16 sum_l s_l U_il^2
    # m_i Q_ii is slack z.
    zw=16*wdot(V[i],s,V[i])*m[i]
    for x,z in rowopts(m,i,b):
        if z*(32-z)<zw:continue
        if any(wdot(x,m,f)!=p for f,p in zip(F,P[i])):continue
        if any(wdot(x,m,u)!=2*p for u,p in zip(U,FSD[i])):continue
        rows.append((x,z//m[i]))
    if not rows:return
    opts.append(rows)
 ZU=wmul(V,s,U) # U W U^t
 # row-based recursive completion
 def go(A,Q):
    i=len(A)
    if i==n:
        # cubic zero: A m Q = 8 F s U^t
        FSU=wmul(Z,s,U)
        if any(wdot(a,m,q)!=8*y for a,b in zip(A,FSU)for q,y in zip(Q,b)):return
        yield A,Q
        return
    for x,z in opts[i]:
        if any(a[i]!=x[j]for j,a in enumerate(A)):continue
        d=tuple(4*(x[j]-FSF[i][j])-wdot(a,m,x)for j,a in enumerate(A))
        if any(y*y>z*Q[j][j]for j,y in enumerate(d)):continue
        if wdot(d,m[:i],d)+m[i]*z*z+16*ZU[i][i]>32*z:continue
        H=tuple(a+(v,)for a,v in zip(Q,d))+(d+(z,),)
        if any(wdot(row,m,row)+16*ZU[j][j]>32*row[j]for j,row in enumerate(H)):continue
        if not psd(H):continue
        yield from go(A+(x,),H)
 yield from go((),())
def allmat(m,minr=1,maxr=8):
 for s,R,F,D,U in gen(m,minr,maxr):
    for A,Q in fill(m,s,R,F,D,U):
        yield m,s,R,F,D,U,A,Q
def tall(X):
 m,s,R,F,D,U,A,Q=X;w=m+s
 n=len(m)
 return tuple(tuple(row)+tuple(2*a for a in f)for row,f in zip(A,tr(F)))+tuple(tuple(2*a for a in f+r)for f,r in zip(F,R))
def matrix(X):
 m,s=X[:2];w=m+s
 return tuple(wt(row,w)for row in tall(X))
def validate(X):
 m,s,R,F,D,U,A,Q=X;B=matrix(X);n=len(B)
 S=mul(B,B);Z=mul(S,B)
 assert all(Z[i][j]==4*S[i][j]+32*B[i][j]for i in range(n)for j in range(n))
def summ(m):
 C=Counter();allx=[]
 for X in allmat(m):
    validate(X)
    m,s,R,F,D,U,A,Q=X
    key=any(any(t)for t in D),any(any(t)for t in Q)
    C[key]+=1
    allx.append(X)
 return C,allx

# Degrees on a transfer at minimum valuation one. We divide all by two.
from math import gcd
AL=tuple(a for a in range(-3675,3676,2) if a and not 3675%a
         and abs(a) not in (1,3,5,7,25,49))
AH=tuple(2*a for a in range(-3675,3676,2) if abs(a)>1 and not 3675%a)

def complement(B):
 # find annihilator rows y_i mod32 summands for B z =r
 A=[list(row)for row in B];n=len(B);P=[[int(i==j)for j in range(n)]for i in range(n)]
 for j in range(n):
    t,a,b=min((gcd(v,32),a,b)for a,r in enumerate(A[j:],j)for b,v in enumerate(r[j:],j))
    if t==32:break
    A[j],A[a]=A[a],A[j];P[j],P[a]=P[a],P[j]
    for r in A:r[j],r[b]=r[b],r[j]
    y=pow(A[j][j]//t,-1,32)
    for M in A,P:M[j]=[v*y%32 for v in M[j]]
    for i in range(j+1,n):
       y=A[i][j]//t
       for M in A,P:M[i]=[(v-y*u)%32 for v,u in zip(M[i],M[j])]
 return tuple(tuple((32//gcd(A[i][i],32))*u%32 for u in P[i]) for i in range(n))
def output(X,k):
 m,s=X[:2];w=m+s
 B=matrix(X);n=len(B)
 Q=tuple(tuple(32*(i==j)+4*B[i][j]-x for j,x in enumerate(row))for i,row in enumerate(mul(B,B)))
 U=complement(B)
 assert not any(x%32 for row in mul(U,B)for x in row)
 print(k,len(m),len(s),*w)
 for M in B,Q,U:
    for row in M:print(*row)

def pairs(p,q,d,e):
 a=defaultdict(list)
 for v in combinations_with_replacement(AL,4):a[sum(v)].append(v)
 allowed=lambda x,h,b: (x-4*(1-b)*h)%(16*h)==0 and (x-4*(2-b)*h)%35==0
 ax=[x for x in range(-29400,29401,4)if allowed(x,p,d)]
 bx=[x for x in range(-29400,29401,4)if allowed(x,q,e)]
 for x,y in product(ax,bx):
    if (x+y)//2 not in a or (x-y)//2 not in a:continue
    for v,w in product(a[(x+y)//2],a[(x-y)//2]):
        yield v,w,x,y

f1=(1,)*8
f2=(1,)*4+(-1,)*4
cols=tuple(z for z in product((-1,1),repeat=8)if z[0]==1 and not dot(z,f1)and not dot(z,f2))
@lru_cache(None)
def hs(t):
 if t%8==4:d=0
 elif not t%16:d=1
 else:return ()
 return tuple((h,d)for h in (i//2 for i in AH)if (t-4*(1-d)*h)%(16*h)==0 and (t-4*(2-d)*h)%35==0)
def groups(a,s=0,f=()):
 yield f
 if len(f)>=5:return
 for i in range(s,len(cols)):
    z=cols[i]
    if any(dot(t,z)for t in f):continue
    if not hs(dot(z,a)):continue
    yield from groups(a,i+1,f+(z,))
def records():
 for p,q,d,e in product((7,49),(5,25),(0,1),(0,1)):
    for v,w,x,y in pairs(p,q,d,e):
        yield p,q,d,e,v,w,x,y
def records8():
 for p,q,d,e,v,w,x,y in records():
    a=v+w
    assert (p,d)in hs(x) and (q,e)in hs(y)
    for F in groups(a):
        yield a,(f1,f2)+F,(((p,d),),((q,e),))+tuple(hs(dot(z,a))for z in F)

def mod(A,b,p,e):
    L=p**e
    if not b:return True
    A=[list(x)+[y]for x,y in zip(A,b)]
    m=len(A);n=len(A[0])-1
    for i in range(min(n,m)):
        d,t,u=min((gcd(L,A[x][y]),x,y)for x in range(i,m)for y in range(i,n))
        if d==L:return all(not r[-1]%L for r in A[i:])
        A[i],A[t]=A[t],A[i]
        for row in A:row[i],row[u]=row[u],row[i]
        c=pow(A[i][i]//d,-1,L)
        A[i]=[x*c%L for x in A[i]]
        if A[i][-1]%d:return False
        for j in range(i+1,m):
            y=A[j][i]//d
            A[j]=[(x-y*t)%L for x,t in zip(A[j],A[i])]
    return n>=m or all(r[-1]%L==0 for r in A[n:])
def odd(X,a,p):
    B=matrix(X);n=len(B);w=X[0]+X[1]
    S=tuple(tuple(32*(i==j)+4*B[i][j]-x for j,x in enumerate(row))for i,row in enumerate(mul(B,B)))
    L=p*p if p!=3 else 3
    A=[];b=[]
    for i,r in enumerate(a):
        q=gcd(r,L)
        if p!=3:q=max(q,p)
        if q==1:continue
        A.append(tuple(v*(L//q) for v in S[i]))
        b.append(((4*r if p!=3 and q==p else 0)+4*r-dot(B[i],a))*(L//q))
    return mod(A,b,p,2 if p!=3 else 1)

def reader(src):
    for line in open(src):
        t=iter(map(int,line.split()))
        k,n,r=next(t),next(t),next(t)
        def get(j):return tuple(next(t)for _ in range(j))
        m=get(n);s=(1,)*r;a=get(n);h=get(r)
        A=tuple(get(n)for _ in range(n))
        u=[get(n+1)for _ in range(r)]
        D=tuple(z[0]for z in u);F=tuple(z[1:]for z in u);R=tuple(tuple(2*D[i]*(i==j)for j in range(r))for i in range(r))
        Q=tuple(tuple(32*(i==j)//m[i]+4*A[i][j]-wdot(A[i],m,A[j])-4*dot(x,y)for j,y in enumerate(tr(F)))for i,x in enumerate(tr(F)))
        X=(m,s,R,F,(),(),A,Q)
        yield k,X,a+tuple(2*x for x in h)
def determinant_ok(B,a):
    return all(dot(v,a)%32==0 for v in complement(B))
