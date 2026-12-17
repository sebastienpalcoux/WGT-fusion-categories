"""Exact verification of the positive dyadic valuation-six obstruction.

Compile dyadic6.cpp as described there. Run python3 dyadic6.py ./dyadic6.
The last two arguments (optional) select a single pair n,N.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd
import subprocess
import sys


def partitions(n, start=1):
    if n==0:
        yield ()
        return
    for s in (1,2,4):
        if start<=s<=n:
            for m in partitions(n-s,s):
                yield (s,)+m


@lru_cache(None)
def validvak(n,N):
    """Orbit lengths l and signed vacuum weights made positive."""
    result=[]
    for m in partitions(n-1):
        l=(1,)+m
        def add(a=(),residual=64-4*N):
            i=len(a)
            if i==len(l):
                if residual==0:
                    result.append((l,a))
                return
            start=a[-1] if i>1 and l[i]==l[i-1] else 1
            for z in range(start,8,2):
                cost=z*z*l[i]
                if cost>residual:
                    break
                add(a+(z,),residual-cost)
        add()
    return result


@lru_cache(None)
def brows(l,a,m,h,row_sum):
    """All b rows satisfying their own diagonal and vacuum equations."""
    result=[]
    def add(b=(1,),residual=(16-4*h-m)*8):
        i=len(b)
        if i==len(l):
            if residual==0 and sum(x*y for x,y in zip(b,a))==-4*row_sum:
                result.append(b)
            return
        for z in range(-4*l[i],4*l[i]+1):
            if (z-l[i])%2 or (z*m)%l[i]:
                continue
            cost=m*z*z*(8//l[i])
            if cost<=residual:
                add(b+(z,),residual-cost)
    add()
    return result


def graphs(stream):
    for line in stream:
        n,h,t,*args=map(int,line.split())
        m=tuple(args[:t])
        x=tuple(args[t:2*t])
        it=iter(args[2*t:])
        M=[[0]*t for _ in range(t)]
        for i in range(t):
            for j in range(i,t):
                M[i][j]=next(it)
                assert M[i][j]*m[i]%m[j]==0
                M[j][i]=M[i][j]*m[i]//m[j]
        for i in range(t):
            if i>=h:
                assert (1+4*sum(M[i][j]*x[j] for j in range(h)))%5==0
            if i<h or x[i]==0:
                assert (1+4*sum(M[i][j]*x[j] for j in range(h,t)))%3==0
        yield n,h,t,m,x,tuple(map(tuple,M))


def combos(G):
    """Complete b using H-H dot products and transport at all low rows."""
    n,h,t,m,x,M=G
    MM=[[sum(M[i][k]*M[k][j] for k in range(t)) for j in range(t)] for i in range(t)]
    for l,a in validvak(n,sum(m)):
        R=[brows(l,a,m[i],MM[i][i],sum(M[i])) for i in range(t)]
        if any(not r for r in R):
            continue
        idx=sorted(range(t),key=lambda i:len(R[i]))
        b=[None]*t
        def rec(i):
            if i==t:
                yield G,l,a,tuple(b)
                return
            j=idx[i]
            for v in R[j]:
                if any(sum((8//s)*c*d for s,c,d in zip(l,v,b[k]))*m[k] != -32*MM[j][k]
                       for k in idx[:i]):
                    continue
                b[j]=v
                def fails(I,q):
                    return all(b[k] is not None for k in I) and any(
                        (a[r]+4*sum((m[k]*b[k][r]//l[r])*x[k] for k in I))%q
                        for r in range(1,len(l)))
                if not fails(range(h),5) and not fails(range(h,t),3):
                    yield from rec(i+1)
            b[j]=None
        yield from rec(0)


def subsets(G,l,a,b):
    """Try the intersections with each odd principal block."""
    n,h,t,m,x,M=G
    for q,I in [(5,range(h)),(3,[j for j in range(h,t) if x[j]])]:
        def works(J):
            if any((a[r]+4*sum((m[k]*b[k][r]//l[r])*x[k] for k in J))%q
                   for r in range(1,len(l))):
                return False
            if any((1+4*sum(M[i][j]*x[j] for j in J))%q for i in range(t) if i not in I):
                return False
            for T in [I,J]:
                c=a[0]+4*sum(m[k]*x[k] for k in T)
                if any((1+4*sum(M[i][j]*x[j] for j in T)-c*x[i])%q for i in J):
                    return False
            return True
        if not any(works(J) for k in range(1,len(I)+1) for J in combinations(I,k)):
            return False
    return True


def matrices(v):
    """Recover the odd-odd block, using the vacuum to solve for each diagonal."""
    (n,h,t,m,x,M),l,a,b=v
    assert n==4 and max(l)<=2
    u=len(l)
    K=[[0]*(u+t) for _ in range(u+t)]
    for i in range(u):
        K[0][i]=l[i]*a[i]
        K[i][0]=a[i]
    for i in range(t):
        for j in range(t):
            K[u+i][u+j]=4*M[i][j]
        for j in range(u):
            K[u+i][j]=2*b[i][j]
            K[j][u+i]=2*m[i]*b[i][j]//l[j]
    def ortho(i):
        for j in list(range(i+1))+list(range(u,u+t)):
            if sum(K[i][k]*K[k][j] for k in range(u+t))!=64*(i==j):
                return False
        return True
    def rec(i):
        if i==u:
            yield tuple(map(tuple,K))
            return
        for r in product(*(range(-12+s%2,13,2) for s in l[i+1:])):
            if any(z*l[i]%l[j] for j,z in enumerate(r,i+1)):
                continue
            for j,z in enumerate(r,i+1):
                K[i][j]=z
                K[j][i]=z*l[i]//l[j]
            K[i][i]=0
            d=-sum(K[i][k]*K[k][0] for k in range(u+t))
            if d%a[i]:
                continue
            K[i][i]=d//a[i]
            if (K[i][i]-l[i])%2==0 and ortho(i):
                yield from rec(i+1)
    yield from rec(1)


def validvals(v,K):
    """Try exact signed degrees. Use the first isolated pair to prune."""
    (n,h,t,m,x,M),l,a,b=v
    u=len(l)
    L=[s*3**i*5**j for i in range(1,5) for j in range(1,5) for s in (-1,1)]
    X=[s*3**j for j in range(1,5) for s in (-1,1)]
    Y=[s*5**j for j in range(1,5) for s in (-1,1)]
    H=[]
    for i in range(t):
        if i<h:
            H.append([2*z for z in X if z%5==x[i]])
        elif x[i]:
            H.append([2*z for z in Y if (z-x[i])%3==0])
        else:
            H.append([2*z for z in L])
    pairs=[]
    for i,j in product(range(h),range(h,t)):
        if (M[i][i],M[i][j],M[j][i],M[j][j])!=(0,-1,-2,1) or b[i]!=b[j]:
            continue
        if all(M[i][r]==M[j][r]==0 for r in range(t) if r not in (i,j)):
            pairs.append((i,j))
    assert pairs
    i,j=pairs[0]
    def test(rows):
        for r in rows:
            w=vec[r]//gcd(vec[r],2)
            if sum(k*d for k,d in zip(K[r],vec) if k)%(64*w):
                return False
        return True
    def rec():
        if None not in vec:
            if test(range(len(vec))):
                yield tuple(vec)
            return
        blanks=[r for r in range(u,t+u) if vec[r] is None]
        nextvar=min(blanks,key=lambda r:sum(bool(K[r][k]) for k in blanks))
        for z in H[nextvar-u]:
            vec[nextvar]=z
            complete=[r for r in range(t+u) if vec[r] is not None and
                      all(d is not None for k,d in zip(K[r],vec) if k)]
            if test(complete):
                yield from rec()
        vec[nextvar]=None
    for a0,b0 in product(H[i],H[j]):
        if (a0-b0)%8:
            continue
        for d in product(L,repeat=u-1):
            vec=[1,*d]+[None]*t
            vec[u+i]=a0
            vec[u+j]=b0
            if test([u+i,u+j]):
                yield from rec()


def check(stream):
    counts=Counter()
    for G in graphs(stream):
        counts['M']+=1
        for v in combos(G):
            counts['b']+=1
            if not subsets(*v):
                continue
            counts['P']+=1
            for K in matrices(v):
                counts['K']+=1
                for d in validvals(v,K):
                    counts['d']+=1
                    print('SURVIVOR',v,K,d)
    return [counts[q] for q in ('M','b','P','K','d')]


if __name__=='__main__':
    assert __debug__, 'Run without -O'
    jobs=[(n,N) for n in (4,8) for N in range(3,17-n//4) if (n+4*N)%8==0]
    if len(sys.argv)==4:
        jobs=[tuple(map(int,sys.argv[2:]))]
    print('n N M b P K degrees',flush=True)
    for n,N in jobs:
        with subprocess.Popen([sys.argv[1],str(n),str(N)],stdout=subprocess.PIPE) as p:
            result=check(p.stdout)
            assert p.wait()==0
        print(n,N,*result,flush=True)
        assert result[-1]==0
