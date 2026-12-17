"""Unrestricted simultaneous packets at 7 and 13. Python 3.10+, C++17.

Run python3 -B joined713.py with seed713.cpp alongside it.
The seed and lifting routines adapt the joint 7,11 verifiers.
"""
from collections import defaultdict, Counter
from functools import cache
from itertools import product, combinations
from math import gcd, prod, isqrt
from pathlib import Path
import os, subprocess, tempfile

@cache
def L(n):
    if n == 1474560:
        M = 16*L(92160)[0]*40961*163841*286721*737281
        assert M%2**17 == M%27 == 0
        assert pow(2,n,M//2**17) == pow(3,n,M//27) == 1
        return M,17,3
    q,t=2**n-1,3**n-1
    a=b=0
    while t%2==0:t//=2;a+=1
    while q%3==0:q//=3;b+=1
    r=gcd(q,t)*2**a*3**b
    return r,a,b
def degree(term,mod):
    z,x,y=term
    return z*pow(2,x,mod)*pow(3,y,mod)%mod

def k(t,p=7,j=1):return (-j*degree(t,p)+p//2)%p-p//2
def signed(t,M=-1):return k(t)*(degree(t,M) if M>0 else t[0]*2**t[1]*3**t[2])
def possible(row,j):
    shared=[(k(t),k(t,13,j)) for t in row if t[0]==1]
    return sum(v*v for u,v in shared)<=j*(13-j)-2 and sum(u*v for u,v in shared)==-j

def admissible_signs(row):
    counts=Counter(row)
    positive=sum(k(t)==1 for t in row)
    for e,size in [(1,positive),(-1,6-positive)]:
        if sum(m%2 for t,m in counts.items() if k(t)==e)>6-size:
            return False
    return True

def keep(row):
    return admissible_signs(row) and any(possible(row,j) for j in range(1,5))

def matches(sets,M):
    front,back=[],[]
    a,b=1,1
    for c in sorted(sets,key=len,reverse=True):
        if a>b:front,back=back,front;a,b=b,a
        front.append(c)
        a*=len(c)
    def sums(side):
        for I in product(*side):
            yield sum(x for x,t in I)%M,tuple(t for x,t in I)
    if a>b:front,back=back,front
    d=defaultdict(list)
    for v,r in sums(front):d[v].append(r)
    for u,s in sums(back):
        for r in d.get((1-u)%M,()):
            yield tuple(sorted(r+s))
def lift(rows,m,n):
    M,a,b=L(n)
    T,e,f=L(m)
    assert M%T==0 and n%m==0
    @cache
    def changes(t):
        z,x,y=t
        out=[]
        for i,j in product([x] if x<e else range(x,n+a,m),[y] if y<f else range(y,n+b,m)):
            u=z,i,j
            assert signed(t,T)%T==signed(u,T)%T
            out.append((signed(u,M),u))
        return out
    S=set()
    for r in rows:
        sets=[changes(t) for t in r]
        for s in matches(sets,M):
            if keep(s):S.add(s)
    return S

def ds(r):return [d*2**x*3**y for d,x,y in r]
def trace_positions(r,T,p,cap):
    a=1 if p==2 else 2
    for m in range(1,1<<6):
        V=[i for i in range(6) if m>>i&1]
        u=sum(signed(r[i],p**cap)for i in V)-1
        maxe=cap
        if u%p:continue
        while u%(p**maxe):maxe-=1
        mine=max(r[i][a] for i in V)+(2 if p==2 else 1)
        if mine>maxe:continue
        mask=0
        for k,(i,j) in enumerate(T):
            if i in V and r[i][a]>=r[j][a] or j in V and r[j][a]>=r[i][a]:
                mask|=1<<k
        yield mine,maxe,m,mask

def admissible(r,cap):
    C=Counter(r)
    T=list(combinations(range(6),2))
    ds=[z*2**x*3**y for z,x,y in r]
    alpha=max(x for z,x,y in r)
    beta=max(y for z,x,y in r)
    def avail(i,h):
        d=r[i];f=r[h]
        g=gcd(ds[i],ds[h])
        return (2*g*min(C[d],C[f])-1)//(91 if d[0]==f[0]==1 else 7)
    L1=[avail(i,h) for i,h in T]
    if min(L1)==0:return
    den=[sum(1<<k for k,x in enumerate(L1) if x<a) for a in (2,3,6)]
    X=list(trace_positions(r,T,2,cap));Y=list(trace_positions(r,T,3,cap))
    for (a,u,w,h),(b,v,t,g) in product(X,Y):
        if u<alpha or v<beta:continue
        if den[0]&h or den[1]&g or den[2]&g&h:continue
        yield max(a,alpha),u,max(b,beta),v,w,t
@cache
def crt(a,b,j):
    z=2**a*3**b
    return any(13*z%7==e%7 and 7*z*j%13==e%13 for e in [1,-1])

def smallsq(R,j,cap):
    C=defaultdict(list)
    for r in R:
        if any(x>cap or y>cap for z,x,y in r)or not possible(r,j):continue
        assert sum(map(signed,r))==1
        for a,u,b,v,w,t in admissible(r,cap):
            for x in range(a,u+1):
                for y in range(b,v+1):
                    if crt(x,y,j) and 7**4*91*2**x*3**y<min(ds(r))**6:C[x,y].append((r,w,t))
    return C
def den(r,w,t,i,j):
 x=r[i];y=r[j]
 d=gcd(ds(r)[i],ds(r)[j])
 return d, (13 if x[0]==y[0]==1 else 1)*prod(p for a,m,p in [(1,w,2),(2,t,3)] if m>>i&1 and x[a]>=y[a] or m>>j&1 and y[a]>=x[a])
def first():
    assert L(36)==(10087262640,4,3)
    with tempfile.TemporaryDirectory() as tmp:
        source=Path(__file__).with_name('seed713.cpp')
        exe=Path(tmp)/'seven'
        extra=['-fsanitize=undefined','-fno-sanitize-recover=all'] if os.getenv('RANK_SANITIZE') else []
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',*extra,source,'-o',exe],check=True)
        p=subprocess.run([exe],text=True,capture_output=True,check=True)
    print('Seed lists W Y Z all rows',p.stderr.strip(),flush=True)
    for line in p.stdout.splitlines():
        r=tuple(zip(*[iter(map(int,line.split()))]*3))
        assert len(r)==6 and sum(map(signed,r))%L(36)[0]==1
        yield r


def ranges(r,w,t,i):
    d=ds(r)[i]
    out=[]
    for h in range(6):
        g,q=den(r,w,t,i,h)
        out.append(range((d//g)*q,(2*d+6)//7,(d//g)*q))
    return out

def moments(r,Y):
    # Enumerate four entries, then solve the last two via the discriminant.
    C=list(map(signed,r))
    i,j,*tail=sorted(range(6),key=lambda i:-len(Y[i]))
    a,b=C[i],C[j]
    assert a+b
    for vals in product(*(Y[h] for h in tail)):
        s=-sum(C[h]*z for h,z in zip(tail,vals))
        t=-sum(C[h]*z*z for h,z in zip(tail,vals))
        n,u=divmod((a+b)*t-s*s,a*b)
        if u or n<0 or isqrt(n)**2!=n:continue
        for delta in {isqrt(n),-isqrt(n)}:
            x,v=divmod(s+b*delta,a+b)
            y=x-delta
            if v or x not in Y[i] or y not in Y[j]:continue
            assert a*x+b*y==s and a*x*x+b*y*y==t
            yield (a*x**3+b*y**3+sum(C[h]*z**3 for h,z in zip(tail,vals)))

def audit(R):
    profiles={}
    for j in range(1,5):
        C=smallsq(R,j,120)
        print('Index',j,'exponent pairs',len(C),'choices',sum(map(len,C.values())))
        for (a,b),rows in C.items():
            M=91*2**a*3**b
            for row in rows:
                profiles[row]=min(M,profiles.get(row,M))
    print('Combined profiles',len(profiles))
    tally=Counter()
    for (r,w,t),M in sorted(profiles.items()):
        D=ds(r)
        _,i=min((prod(map(len,ranges(r,w,t,h))),h) for h in range(6)
                if D.count(D[h])==1 and D[h]**2<M)
        cubic=list(moments(r,ranges(r,w,t,i)))
        if not cubic:
            tally[2]+=1
        else:
            print('Cubic required',list(map(signed,r)),'masks',w,t,
                  'degree',D[i],'min M',M,'moments',sorted(cubic))
            assert D[i]**3<7*M and all(cubic)
            tally[3]+=1
    print('Exclusions by last moment',sorted(tally.items()))

def report(R,n):
    a,b=L(n)[1:]
    def least(r):
        return min((z*2**x*3**y for z,x,y in r if x<a and y<b),default=0)
    H={r for r in R if least(r)==0}
    d=max(map(least,R),default=0)
    print('Period',n,'thresholds',a,b,'rows',len(R),
          'no exact term',len(H),'largest least exact degree',d,flush=True)
    return H,d

def main():
    if not __debug__:raise SystemExit('Enable assertions.')
    R={r for r in first() if keep(r)}
    m=36
    report(R,m)
    for n in (180,360,720,1440,2880,8640,25920):
        R=lift(R,m,n)
        H,d=report(R,n)
        m=n
    # Every representative in the unresolved rows is also the
    # representative for the divisor period 2880.
    m=2880
    assert max(max(x,y)for r in H for z,x,y in r)<m
    assert 25920%m==0 and L(25920)[0]%L(m)[0]==0
    for n in (11520,92160,1474560):
        H,e=report(lift(H,m,n),n)
        d=max(d,e)
        m=n
    assert not H and d**6<2**120
    print('Uniform bound on a proper degree',d)
    audit(R)
    print('Simultaneous packets at 7 and 13 excluded.')

if __name__=='__main__':main()

