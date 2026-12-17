#!/usr/bin/env python3
"""Exact ternary and active orbit tests, ordinary dimension 216000 squared.
Requires Python 3.9+, the standard library, and g++ with C++20 and __int128.
Use together with orbit.cpp. Both phases of the search use
necessary conditions. Every inconclusive arithmetic test retains its case.
"""
from collections import Counter
from math import gcd,isqrt
from pathlib import Path
import itertools as it
import math
import os
import subprocess
import sys
import tempfile

def psd(H):
    """Positive semidefiniteness by integer Schur complements."""
    from math import gcd
    a = [list(r) for r in H]
    while a:
        p = a[0][0]
        if p<0 or (p==0 and any(a[0])):
            return False
        if p==0:
            a = [r[1:] for r in a[1:]]
            continue
        b = [[p*y-r[0]*z for y,z in zip(r[1:],a[0][1:])] for r in a[1:]]
        g = gcd(*(x for r in b for x in r)) or 1
        a = [[x//g for x in r] for r in b]
    return True

def kernel(M):
    W=[list(r)for r in M]
    n=len(W[0])
    pivots=[]
    for j in range(n):
        p=len(pivots)
        k=next((k for k in range(p,len(W)) if W[k][j]),None)
        if k is None:continue
        W[k],W[p]=W[p],W[k]
        r=W[p];g=gcd(*r)
        W[p]=r=[x//g for x in r]
        for k,row in enumerate(W):
            if k==p or not row[j]:continue
            a,b=r[j],row[j]
            v=[a*x-b*y for x,y in zip(row,r)]
            h=gcd(*v)
            W[k]=[x//h for x in v]if h>1 else v
        pivots.append(j)
    from math import lcm
    for k in range(n):
        if k in pivots:continue
        d=lcm(*(abs(v[j])//gcd(v[j],v[k])for j,v in zip(pivots,W)))
        z=[0]*n;z[k]=d
        for j,v in zip(pivots,W):z[j]=-d*v[k]//v[j]
        yield z
def okdegs(S,U,choices):
    if not U:return True
    n=len(U)
    vals=[u[0]+sum(x*c[0]*r[-1]for x,c,r in zip(u[1:],choices,S))for u in U]
    if any(x%9 for x in vals):return False
    target=tuple((-x//9)%3 for x in vals)
    if not any(target):return True
    lead={}
    binary=[]
    def red(v):
        for j,u in lead.items():
            if v[j]:v=tuple((x-v[j]*y)%3 for x,y in zip(v,u))
        return v
    for i,(r,c)in enumerate(zip(S,choices)):
        if len(c)==1 or not r[-1]%3:continue
        v=tuple((u[i+1]*r[-1]*((c[1]-c[0])//9))%3 for u in U)
        if len(c)==2:binary.append(v);continue
        assert set((a-c[0])%27 for a in c)=={0,9,18}
        v=red(v)
        if not any(v): continue
        j=next(r for r,x in enumerate(v)if x)
        lead[j]=tuple(x*v[j]%3 for x in v)
    target=red(target)
    if not any(target):return True
    binary=[red(v)for v in binary if any(red(v))]
    states={tuple([0]*n)}
    for v in binary:
        states=states|{tuple((x+y)%3 for x,y in zip(a,v)) for a in states}
        if target in states:return True
    return False

def forms(A,S,H):
    """Weighted forms for 18I +/- (T-9I)."""
    d = [1]+[s[-1] for s in S]
    M = [[A-9]+[3*m*k for a,k,i,j,v,m in S]]
    for row,(a,k,i,j,v,m) in zip(H,S):
        M.append([3*m*k]+[9*m*x for x in row])
    return tuple([[18*d[i]*(i==j)+sg*t for j,t in enumerate(r)]
                  for i,r in enumerate(M)] for sg in (-1,1))

def plus_X(A,S,H):
    B = forms(A,S,H)[0]
    seq = [0]+[i for i,row in enumerate(S,1) if row[0]]
    return list(kernel([[B[i][j] for j in seq] for i in seq]))


def xdegree(a,k,A):
    assert a
    for d in (24,48,96,192):
        x=d if (d//3-A*k)%3==0 else -d
        if (x//12-a)%5==0:
            return x
    raise ValueError((a,k,A))

def readgraphs(path):
 for l in open(path):
    A,n,*v=map(int,l.split())
    S=[(*v[3*i:3*i+2],0,0,0,v[3*i+2])for i in range(n)]
    H=[[0]*n for _ in range(n)]
    z=3*n
    for i in range(n):
        for j in range(i,n):
            H[i][j]=v[z];z+=1
            H[j][i]=H[i][j]*S[i][-1]//S[j][-1]
    assert z==len(v)
    yield 18-A,[(-a,k,i,j,v,m) for a,k,i,j,v,m in S],[[-t for t in r] for r in H]
def test(A,S,H):
    n=len(S)
    w=[1]+[s[-1]for s in S]
    L=forms(A,S,H)[1]
    for i,b in enumerate(w):L[i][i]-=18*b
    R=[[324*v*(i==j)-sum(a*b//u for a,b,u in zip(g,h,w)) for j,h in enumerate(L)] for i,(v,g) in enumerate(zip(w,L))]
    if not psd(R):return 'budget'
    V=plus_X(A,S,H)
    x=[s for s in S if s[0]]
    for v in V:
        if (v[0]+sum(xdegree(s[0],s[1],A)*s[-1]*y for s,y in zip(x,v[1:])))%27:return 'Xkernel'
    # Y^T and X^T support ramification
    ram=any(v[0]%9 for v in V)
    if ram and any(s[-1]==1 for s in S if not s[0]):return 'Ysingleton'
    U=list(kernel(forms(A,S,H)[0]))
    choices=[]
    for s in S:
        a,k,i,j,v,m=s
        if a:
            choices.append((xdegree(a,k,A),))
        else:
            choices.append(tuple(d if d//3%3==A*k%3 else -d for d in (15,75,375) if d!=15 or (m%4==0 and (not ram or m>=8))))
    return 'open' if okdegs(S,U,choices) else 'degrees'

def budget(A,S,H):
    w=[1]+[r[-1] for r in S]
    L=forms(A,S,H)[1]
    for i,b in enumerate(w):L[i][i]-=18*b
    R=[[324*v*(i==j)-sum(a*b//u for a,b,u in zip(g,h,w)) for j,h in enumerate(L)] for i,(v,g) in enumerate(zip(w,L))]
    return w,R
def spend(R,m,c):return [[x-m*a*b for x,b in zip(r,c)] for a,r in zip(c,R)]

def preproc(R):
    # fraction-free LDL of R
    W=[r[:]for r in R];ans=[];n=len(R);D=1
    for i in range(n):
        p=W[i][i]
        assert p>=0
        ans.append((D,p,W[i][i+1:]))
        if not p:
            assert not any(W[i][i+1:])
            continue
        for j in range(i+1,n):
            for k in range(j,n):
                W[j][k]=(p*W[j][k]-W[i][j]*W[i][k])//D
        D=p
    return ans
def AF(case):
 A,S,H,U,d=case
 w,R=budget(A,S,H)
 L=forms(A,S,H)[0]
 return [[9*x for x in r]for r in L], R
def pick(case,R,side):
    """Schur test, incorporating the least multiplicity at each prefix."""
    A,S,H,U,d=case
    w=[1]+[r[-1] for r in S]
    perm=[0]+sorted(range(1,len(w)),key=lambda i:R[i][i]/w[i]**2)
    P=[[R[i][j]for j in perm]for i in perm]
    pre=preproc(P)
    n=len(w)
    c=[0]*n
    def gen(i,m,bottom,offset,x5,y2):
        if i==n:
            if x5%5 or y2%2:
                if side=='F' or c[0]%3 or (x5%5 and y2%2):return
                if x5%5:
                    ad=xdactive(c,A,d)
                    if ad and abs(ad)==24 and m%2:
                        m*=2
                        if not psd(spend(R,m,c)):return
            yield m,tuple(c)
            return
        j=perm[i]
        D,p,row=pre[i]
        mx=isqrt(p*(D-m*(D-bottom))//m)
        lower=-((mx+offset[0])//D)
        upper=(mx-offset[0])//D
        if not i:vals=(x for x in range(1,upper+1) if x%9)
        else:
            r=S[j-1][1]*w[j]*A*c[0]*3
            vals=range(lower+(r-lower)%9,upper+1,9)
        for x in vals:
            b=math.lcm(m,3*w[j]//gcd(3*w[j],x))if i else 1
            c[j]=x
            u=D*x+offset[0]
            if b!=m and (p*(D-b*(D-bottom))<b*u*u or D<b*(D-bottom)):continue
            fx=x5+x*d[j-1]if i else x
            fy=y2+(0 if d[j-1] else x)if i else x
            if p:
                assert u*u<=p*bottom
                z=[(p*v-u*a)//D for v,a in zip(offset[1:],row)]
                yield from gen(i+1,b,(p*bottom-u*u)//D,z,fx,fy)
            else:
                assert u==0
                yield from gen(i+1,b,bottom,offset[1:],fx,fy)
    yield from gen(0,1,1,[0]*n,0,0)


def covers(case,R,cs,lim=10000):
    # A pivot coordinate with positive residual diagonal has to be used.
    # Order just its contributors and leave all unrelated rows available.
    rows=sorted(cs,key=lambda p:(-sum(x*x for x in p[1]),p))
    n=len(R)
    tab=[]
    for j,(m,c)in enumerate(rows):
        nz=[(i,m*x*x)for i,x in enumerate(c)if x]
        tab.append((m,c,nz))
    calls=0
    F=[]
    def rec(R,allowed):
        nonlocal calls
        calls+=1
        if calls>lim:raise OverflowError
        if not R[0][0]:
            if not any(any(r)for r in R):yield tuple(F)
            return
        sets=[[] for i in range(n)]
        good=[]
        for j in allowed:
            m,c,nz=tab[j]
            if any(z>R[i][i]for i,z in nz):continue
            good.append(j)
            for i,z in nz:sets[i].append(j)
        pivot=None
        for i,W in enumerate(sets):
            if not R[i][i]:continue
            g=0
            for j in W:
                m,c,_=tab[j]
                g=gcd(g,m*c[i]**2)
            if not g or R[i][i]%g:return
            u=(len(W),R[i][i]//g,i)
            if pivot is None or u<pivot:pivot=u
        _,_,i=pivot
        erased=set()
        for j in sets[i]:
            m,c,_=tab[j]
            R1=spend(R,m,c)
            if psd(R1):
                F.append((m,c))
                yield from rec(R1,[z for z in good if z not in erased])
                F.pop()
            erased.add(j)
    yield from rec(R,range(len(rows)))


def degcandidates(a,k,A,m):
    if a:return (xdegree(a,k,A),)
    return tuple(d if d//3%3==A*k%3 else -d for d in (15,75,375)if d!=15 or m%4==0)
def dsc(k,A,m):
    fact=3 if k%3==0 else 1
    ds=[2**i*5**j for i in range(1,7) for j in range(1,4)
        if (i,j)!=(6,3) or k==fact]
    return tuple(fact*r if r%3==(k//fact)*A%3 else -fact*r for r in ds)

def xdactive(c,A,d):
    x5=c[0]+sum(x*t for x,t in zip(c[1:],d))
    if x5%5==0:return None
    assert c[0]%3==0
    # x5 == -9*X modulo five
    return xdegree((3*x5+2)%5-2,c[0]//3,A)
def opts(c,A,m,d):
    v=xdactive(c,A,d)
    if v is not None:return (v,)
    if (c[0]+sum(x for x,t in zip(c[1:],d) if not t))%2:
        assert c[0]%3==0
        return tuple(u if (u//3-A*(c[0]//3))%3==0 else -u for u in (15,75,375))
    return dsc(c[0],A,m)

def inverse(case,F,g):
    A,S,H,U,d=case
    w=[1]+[s[-1] for s in S]
    n=len(w)
    choices=[(1,)]+[degcandidates(a,k,A,m)for a,k,i,j,v,m in S]+[opts(c,A,m,d)for m,c in F]
    L=forms(A,S,H)[1]
    for i,b in enumerate(w):
        if g=='A':
            L[i]=[9*b*int(i==j)for j in range(n)]
        else:L[i][i]-=27*b
    B=[r+[m*c[i] for m,c in F]for i,(r,b) in enumerate(zip(L,w))]
    mods=[243]+[81*m*math.gcd(*v)for v,m in zip(choices[1:n],w[1:])]
    U=list(kernel(forms(A,S,H)[0]))
    for row in U:
        B.append([m*t for m,t in zip(w,row)]+[0]*len(F));mods.append(27)
    target=[0]*len(mods)
    groups={}
    for vals,col in zip(choices,zip(*B)):
        a=tuple(x%m for x,m in zip(col,mods))
        if len(vals)==1:
            target=[(y-x*vals[0])%m for x,y,m in zip(a,target,mods)]
            continue
        groups[a]={i+j for i in groups.get(a,[0]) for j in vals}
    return mods,target,groups


def emit(out,j,mods,target,groups):
    assert len(mods)<=100 and max(mods)<2**30 and len(groups)<1000
    print(j,len(mods),len(groups),file=out)
    print(*mods,file=out)
    print(*target,file=out)
    for coeff,vals in groups.items():
        assert len(vals)<2**30 and all(abs(v)<2**20 for v in vals)
        print(len(vals),*coeff,*sorted(vals),file=out)

def simultaneous(A,S,H):
    if A!=23 or any(k!=1 or (a and xdegree(a,k,A)!=-48)
                    for a,k,_,_,_,m in S):return False
    L=forms(A,S,H)[0]
    for X in [True,False]:
        u=[3]+[int(bool(s[0])==X)for s in S]
        if sum(t*s[-1]for t,s in zip(u[1:],S))!=4:return False
        if any(sum(x*y for x,y in zip(r,u))for r in L):return False
    return True

def candidate_graphs(source,count):
    for j,(A,S,H) in enumerate(readgraphs(source)):
        status=test(A,S,H)
        if status=='open' and simultaneous(A,S,H):
            status='simultaneous'
        g=(A,S,H)
        if status=='open' and cubic(g):
            status='cubic'
        if status=='open' and nonic(g):
            status='nonic'
        if status=='open' and singleton_obstruction(g):
            status='singleton'
        count[status]+=1
        if status=='open':
            d=[xdegree(a,k,A)if a else 0 for a,k,*_ in S]
            yield j,(A,S,H,[],d)

def search(records,side,cpp,folder,cap=400,limit=5000):
    """A search limit always retains the whole case."""
    jobs=folder/(side+'.dat')
    matched=folder/(side+'.out')
    left={}
    submitted={}
    indices=[]
    count=Counter()
    with jobs.open('w') as out:
        for j,case in records:
            R=AF(case)[side=='F']
            cs=list(it.islice(pick(case,R,side),cap+1))
            if len(cs)>cap:
                left[j]=case
                count['many rows']+=1
                continue
            found=False
            try:
                for F in covers(case,R,cs,limit):
                    found=True
                    M,b,G=inverse(case,F,side)
                    emit(out,len(indices),M,b,G)
                    indices.append(j)
            except OverflowError:
                count['many multisets']+=1
                left[j]=case
            if found:submitted[j]=case
            else:count['no multiset']+=1
    with jobs.open() as src,matched.open('w') as dst:
        subprocess.run([cpp,'fit'],stdin=src,stdout=dst,check=True)
    with matched.open() as inp:
        for row in inp:
            i,reason,*_=row.split()
            j=indices[int(i)]
            left[j]=submitted[j]
            count[reason]+=1
    print(side,'multisets tested',len(indices),'accounting',dict(sorted(count.items())),
          'matrices left',len(left),flush=True)
    return left


def cubic(case):
    # An orbit of length three has full ternary inertia.
    # Each row with nonzero mean mod 3 costs at least 1/27.
    A,S,H=case[:3]
    return any(m==3 and
               sum(t[-1]for i,t in enumerate(S)
                   if (H[i][j]+(i==j))%3)>3
               for j,(*_,m) in enumerate(S))

def singleton_obstruction(case):
    """At full height at 2 and 5 the two complementary Weyl columns are singletons."""
    A,S,H=case[:3]
    d=[xdegree(a,k,A) if a else 0 for a,k,*_ in S]
    choices=[]
    changed=False
    for i,(a,k,_,_,_,m) in enumerate(S):
        vals=degcandidates(a,k,A,m)
        if not a and any(abs(t)==192 and H[i][j] and
                         (m==1 or S[j][-1]==1) for j,t in enumerate(d)):
            vals=tuple(x for x in vals if abs(x)!=375)
            changed=True
        choices.append(vals)
    if not changed:
        return False
    U=list(kernel(forms(A,S,H)[0]))
    return not okdegs(S,U,choices)


def nonic(case):
    """Means of ternary cyclotomic integers have denominator dividing two."""
    A,S,H=case[:3]
    return any(s[-1]%9==0 and
               any((row[j]+(i==j))%3 for i,row in enumerate(H))
               for j,s in enumerate(S))

def fixed_degrees(case):
    """The two complementary equations must have the same base degrees."""
    A,S,H=case[:3]
    w=[1]+[r[-1] for r in S]
    choices=[(1,)]+[degcandidates(a,k,A,m) for a,k,i,j,v,m in S]
    upper=list(kernel(forms(A,S,H)[0]))
    for d in it.product(*choices):
        if all(sum(x*y*z for x,y,z in zip(w,d,v))%27==0 for v in upper):
            yield d

def exact_rhs(case,side,F,d):
    """Enumerate every possible y on the base for these rows and degrees."""
    A,S,H=case[:3]
    w=[1]+[r[-1] for r in S]
    b=[-9*m*t for m,t in zip(w,d)]
    if side=='F':
        # b=G(18 I - B)d. Here forms(...)[0] is G(27 I - B).
        for i,row in enumerate(forms(A,S,H)[0]):
            b[i]+=sum(x*t for x,t in zip(row,d))
    mod=[243]+[81*m*abs(t) for m,t in zip(w[1:],d[1:])]
    groups={}
    for m,c in F:
        coef=tuple(x*m for x in c)
        vals=opts(c,A,m,case[4])
        
        # Bit 1 records a degree of 4000 at ell=2, bit 2 one at ell=1.
        # Such an ell=2 needs a same-phase partner at ell=1.
        def flag(y):
            return (2 if c[0]==1 else 1 if c[0]==2 else 0) if abs(y)==4000 else 0
        groups[coef]={(x+y,r|flag(y)) for x,r in groups.get(coef,[(0,0)]) for y in vals}
    parts=[([],1),([],1)]
    for coef,vals in sorted(groups.items(),key=lambda t:-len(t[1])):
        if parts[0][1]>parts[1][1]:
            parts.reverse()
        v,n=parts[0]
        parts[0]=(v+[(coef,vals)],n*len(vals))
    def sums(rows):
        if not rows:
            yield [0]*len(w),0
            return
        coeff=list(zip(*(k for k,v in rows)))
        for t in it.product(*(v for k,v in rows)):
            mask=0
            for _,flag in t:mask|=flag
            yield [sum(a*x[0] for a,x in zip(r,t)) for r in coeff],mask
    lookup={}
    for left,a in sums(parts[0][0]):
        key=tuple((s-x)%q for s,x,q in zip(b,left,mod))
        lookup.setdefault(key,[]).append((left,a))
    for right,z in sums(parts[1][0]):
        key=tuple(x%q for x,q in zip(right,mod))
        for left,a in lookup.get(key,[]):
            if a|z==1:continue
            yield tuple((x+y-s)//(243*m)
                        for x,y,s,m in zip(left,right,b,w))

def joint(case):
    """Return true if some signed base d,y survives both equations."""
    A,S,H=case[:3]
    for d in fixed_degrees(case):
        results=[]
        for side,R in zip('AF',AF(case)):
            rows=list(pick(case,R,side))
            possible=set()
            for F in covers(case,R,rows,1000000):
                possible.update(exact_rhs(case,side,F,d))
            results.append(possible)
            if not possible: break
        if len(results)<2:continue
        common=results[0] & results[1]
        print('A,F,common',A,d,len(results[0]),len(results[1]),len(common),
              flush=True)
        for y in sorted(common):
            divides=neutral_degrees(case,d,y)
            link=parity_link(case,d)
            print('Neutral vector',y,'divisibility',divides,'orbit link',link,flush=True)
            if divides and link:return True
    return False



def cubic_pair(case):
    """Test a necessary common part of the two multisets, f16:cubic-moment."""
    A,S,H=case[:3]
    constraints=[]
    for i,(_,k,*_,size) in enumerate(S):
        if size!=3:continue
        n=sum(row[-1] for j,row in enumerate(S) if (H[j][i]+(i==j))%3)
        if n not in (0,3):return False
        constraints.append((i+1,A*k,n))
    if not constraints:return True
    active,free=AF(case)
    def forced(c):
        return any(n==3 and (c[i]-9*r*c[0])%27
                   for i,r,n in constraints)
    rows=[]
    for m,c in pick(case,free,'F'):
        if forced(c) and not psd(spend(active,m,c)):continue
        rows.append((m,c))
    try:
        for F in covers(case,free,rows,6000):
            if any(n+sum(m for m,c in F if (c[i]-9*r*c[0])%27)>9
                    for i,r,n in constraints):
                continue
            rem=active
            for m,c in F:
                if forced(c):rem=spend(rem,m,c)
            if psd(rem):return True
    except OverflowError:
        return True
    return False

def parity_link(case,d):
    """A dyadically fixed row sees an even sum on a ramified orbit."""
    A,S,H=case[:3]
    for i,di in enumerate(d[1:]):
        if abs(di) not in (96,192):continue
        for j,dj in enumerate(d[1:]):
            if abs(dj)!=375:continue
            n=S[j][-1]
            u=S[i][-1]
            if 2*H[i][j]%(n&-n) or 2*H[j][i]%(u&-u):
                return False
    return True


def divides_test(case,d,y,terms):
    """Test the equation T y = d_N on the base after projecting off one row type."""
    A,S,H=case[:3]
    w=[1]+[r[-1] for r in S]
    L=forms(A,S,H)[0]
    z=[m*(u-27*v)+sum(a*t for a,t in zip(row,y)) for m,u,v,row in zip(w,d,y,L)]
    def check(vec,goal):
        a=0
        for x in vec:a=gcd(a,x)
        return (goal==0 if not a else goal%a==0)
    cols=list(zip(*terms))
    for i,cv in enumerate(cols):
        if not check(cv,z[i]):return False
        if not i:continue
        for row in terms:
            b,a=row[0],row[i]
            if not check((b*x-a*t for t,x in zip(cols[0],cv)),b*z[i]-a*z[0]):return False
    return True


def neutral_degrees(case,d,y):
    """Retain the gcd with each signed group sum, on the F side only."""
    A,S,H=case[:3]
    R=AF(case)[1]
    w=[1]+[r[-1] for r in S]
    want=[m*(243*v-9*u)+sum(a*t for a,t in zip(row,d))
          for m,u,v,row in zip(w,d,y,forms(A,S,H)[0])]
    rows=list(pick(case,R,'F'))
    for F in covers(case,R,rows,1000000):
        groups={}
        for m,c in F:
            key=tuple(m*x for x in c)
            vals=dsc(c[0],A,m)
            table={}
            for x,t in groups.get(key,{0:0}).items():
                for v in vals:
                    u=x+v
                    q=v//3 if v%3==0 else v
                    table[u]=gcd(table.get(u,0),gcd(t,q))
            groups[key]=table
        parts=[([],1),([],1)]
        for key,vals in sorted(groups.items(),key=lambda t:-len(t[1])):
            if parts[0][1]>parts[1][1]:parts.reverse()
            v,n=parts[0]
            parts[0]=(v+[(key,vals)],n*len(vals))
        def sums(side):
            for selection in it.product(*(table.items() for key,table in side)):
                u=[0]*len(w)
                terms=[]
                for (v,h),(row,table) in zip(selection,side):
                    terms.append(tuple(a*h for a in row))
                    for j,a in enumerate(row):u[j]+=a*v
                yield u,terms
        left={}
        for u,terms in sums(parts[0][0]):
            left.setdefault(tuple(a-x for a,x in zip(want,u)),[]).append(terms)
        for u,b in sums(parts[1][0]):
            for a in left.get(tuple(u),()):
                if divides_test(case,d,y,a+b):return True
    return False
