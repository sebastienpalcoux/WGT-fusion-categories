"""Reproduce the four-prime exponent chart at simultaneous packets 7 and 11.
Python 3.10+, g++ with C++17 or CXX. No stored lists except the chart of conclusions."""
from pathlib import Path
import os,subprocess,tempfile
from pairs711 import pairs
from math import gcd,prod
from functools import cache
from itertools import product, combinations
from collections import defaultdict,Counter

@cache
def L(n):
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
    shared=[(k(t),k(t,11,j)) for t in row if t[0]==1]
    return sum(v*v for u,v in shared)<=j*(11-j)-2 and sum(u*v for u,v in shared)==-j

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
            if z==1 and n%10==0 and abs(k(u,11))>2 and abs(k(u,11,2))>4:continue
            out.append((signed(u,M),u))
        return out
    S=set()
    for r in rows:
        sets=[changes(t) for t in r]
        for s in matches(sets,M):
            if n%10 or possible(s,1) or possible(s,2):S.add(s)
    return S

@cache
def eleven(r,j):
    shared=[t for t in r if t[0]==1]
    counts=Counter(k(t,11,j) for t in shared)
    if not possible(r,j):return False
    if j==1:return all(abs(v)<=2 for v in counts)
    if not all(abs(v)<=2 for v in counts):return False
    pair=[t for t in shared if abs(k(t,11,j))==1]
    return not pair or len(pair)==2 and pair[0]==pair[1]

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

def admissible(r,j,cap=80):
    C=Counter(r)
    T=list(combinations(range(6),2))
    ds=[z*2**x*3**y for z,x,y in r]
    alpha=max(x for z,x,y in r)
    beta=max(y for z,x,y in r)
    def avail(i,h):
        d=r[i];f=r[h]
        g=gcd(ds[i],ds[h])
        return (2*g*min(C[d],C[f])-1)//(77 if d[0]==f[0]==1 else 7)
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
    return any(11*z%7==e%7 and 7*z*j%11==e%11 for e in [1,-1])

def smallsq(R,j,cap):
    C=defaultdict(list)
    for r in R:
        if any(x>cap or y>cap for z,x,y in r)or not eleven(r,j):continue
        assert sum(map(signed,r))==1
        for a,u,b,v,w,t in admissible(r,j,cap):
            for x in range(a,u+1):
                for y in range(b,v+1):
                    if crt(x,y,j):C[x,y].append((r,w,t))
    return C
def first():
    assert L(36)==(10087262640,4,3)
    with tempfile.TemporaryDirectory() as tmp:
        source=Path(__file__).with_name('seven711.cpp')
        exe=Path(tmp)/'seven'
        extra=['-fsanitize=undefined','-fno-sanitize-recover=all'] if os.getenv('RANK_SANITIZE') else []
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',*extra,source,'-o',exe],check=True)
        p=subprocess.run([exe],text=True,capture_output=True,check=True)
    print('Seed lists W Y Z all rows',p.stderr.strip(),flush=True)
    for line in p.stdout.splitlines():
        r=tuple(zip(*[iter(map(int,line.split()))]*3))
        assert len(r)==6 and sum(map(signed,r))%L(36)[0]==1
        yield r

def check():
    if not __debug__:raise SystemExit('Enable assertions.')
    R=set(first())
    m=36
    for n in (180,360,720):
        R=lift(R,m,n)
        m=n
        print('Period',n,len(R),sum(possible(r,1) for r in R),sum(possible(r,2) for r in R),flush=True)
    A=min(max(x for z,x,y in r)for r in R)
    B=min(max(y for z,x,y in r)for r in R)
    print('Global minima',A,B)
    assert A>=6 and B>=3
    for j in (1,2):
        C=smallsq(R,j,80)
        assert sorted(C)==pairs(j)
        print('Index',j,'pairs',len(C),'choices',sum(map(len,C.values())),flush=True)
    print('All exponent bounds verified.')
if __name__=='__main__':check()
