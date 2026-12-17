#!/usr/bin/env python3
"""Enumerate the initial marked submatrices of the positive table test.

Usage: python3 positive8.py > marked.txt
No input files, no third-party dependencies. Python 3.9 or later.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm
import sys

# For each orbit we store (size m, positive k, x, y). Here 4x is
# the signed degree mod 5 and 4y the transformed coordinate.
TYPES = ((1,1),(1,3),(2,1),(4,1))

def bal(x):
    return (x+2)%5-2

def valid_x(m,x):
    return abs(x)==1 or abs(x)==2

def cap(m,k):
    return (16-m*(1+k*k))//4-int(k==1)

def cost(m,n):
    return max(m,n)//min(m,n)

def mult(m,n):
    return max(1,n//m)

def components(p):
    """Paths and cycles, using the two mod-5 row equations at each step."""
    out = set()
    def record(A,d,e,cycle):
        n = len(A)
        if cycle:
            versions = []
            for i in range(n):
                for u in (1,-1):
                    indices = [(i+u*j)%n for j in range(n)]
                    edges = [(j-int(u<0))%n for j in indices]
                    versions.append((tuple(A[j] for j in indices),d,
                                     tuple(e[j] for j in edges)))
            out.add(min(versions))
        else:
            out.add(min((A,d,e),(A[::-1],d[::-1],e[::-1])))

    def step(A,d,e,budget,cycle):
        m,k,x,y = A[-1]
        n = len(A)
        left = cap(m,k)
        a,b = bal(2*(y-k)),bal(2*(x-p*k))  # (R x, R y) at this row
        if n>=2:
            h,_,r,s = A[-2]
            left -= cost(m,h)
            a -= e[-1]*mult(m,h)*r
            b -= e[-1]*mult(m,h)*s
        if cycle:
            if n>=3:
                _,_,u,v = A[0]
                _,_,r,s = A[1]
                for sign in (-1,1):
                    if ((a-sign*u)%5==0 and (b-sign*v)%5==0 and
                        (v-1-8*(e[0]*r+sign*x))%5==0 and
                        (u-p-8*(e[0]*s+sign*y))%5==0):
                        record(A,d+(0,),e+(sign,),True)
        else:
            for z in ((0,1,-1) if left else (0,)):
                if (a-z*x)%5==0 and (b-z*y)%5==0:
                    record(A,d+(z,),e,False)
        if n>=4 and e[-1]==e[-2] and m==A[-3][0] and m<=2:
            return
        if not left or not budget:
            return
        for h,j in (((m,k),) if cycle else TYPES):
            w = cost(m,h)
            if h*j*j>budget or w>min(left,cap(h,j)):
                continue
            for z in ((0,1,-1) if n==1 and left>w else (0,)):
                for sign in (1,-1):
                    inv = pow(sign*mult(m,h),-1,5)
                    r,s = bal((a-z*x)*inv),bal((b-z*y)*inv)
                    if valid_x(h,r):
                        step(A+((h,j,r,s),),d+(z,),e+(sign,),
                             budget-h*j*j,cycle)

    for m,k in TYPES:
        for x,y in product((-1,1,-2,2),range(-2,3)):
            if not valid_x(m,x):
                continue
            head = (m,k,x,y)
            step((head,),(),(),15-m*k*k,False)
            # Every vertex in a cycle spends two units in its marked row.
            # Both neighbours must therefore have the same size.
            if cap(m,k)==2:
                for u,v,s in product((-1,1,-2,2),range(-2,3),(-1,1)):
                    step((head,(m,k,u,v)),(0,),(s,),15-2*m,True)

    for A,d,e in sorted(out):
        n = len(A)
        R = [[d[i] if i==j else 0 for j in range(n)] for i in range(n)]
        for i,s in enumerate(e):
            j = (i+1)%n
            R[i][j] = s*mult(A[i][0],A[j][0])
            R[j][i] = s*mult(A[j][0],A[i][0])
        for (m,k,x,y),r in zip(A,R):
            assert (y-k-8*sum(t*w[2] for t,w in zip(r,A)))%5==0
            assert (x-p*k-8*sum(t*w[3] for t,w in zip(r,A)))%5==0
        saturated=[i for i in range(n) if sum(R[i][u]*R[u][i] for u in range(n))==2]
        if any(A[i][0]==A[j][0] and sum(R[i][u]*R[u][j] for u in range(n))>0
               for i in saturated for j in saturated if i<j):continue
        yield A,R

def schur(A,R,sign):
    """Vacuum cost in the test 16I - sign*K >= 0, in orbit coordinates."""
    n = len(A)
    B = [[Fraction(m*(16*(i==j)-8*sign*u)) for j,u in enumerate(r)]
         + [Fraction(4*m*k)] for i,((m,k,x,y),r) in enumerate(zip(A,R))]
    q = Fraction(0)
    for i,row in enumerate(B):
        h = row[i]
        if h<0 or h==0 and any(row[i+1:]):
            return None
        if h:
            q += row[-1]**2/h
            for j in range(i+1,n):
                f = B[j][i]/h
                if f:
                    for b in range(i+1,n+1):
                        B[j][b] -= f*row[b]
    return q

def packages(p):
    for A,R in components(p):
        ep,em = schur(A,R,1),schur(A,R,-1)
        if ep is None or em is None or ep>15 or em>31:
            continue
        cost = sum(m*k*k for m,k,x,y in A)
        hits = sum(m for m,k,x,y in A if k==1)
        v = sum(m*k*x for m,k,x,y in A)
        w = sum(m*k*y for m,k,x,y in A)
        q = []
        for lam in (-16,16):
            b = bal(p+lam)
            u = tuple(bal(y+lam*x) for m,k,x,y in A)
            h = sum(t*m*k for t,(m,k,x,y) in zip(u,A))
            s = sum(m*t*(k*b+8*sum(d*z for d,z in zip(r,u))-lam*t)
                    for (m,k,x,y),r,t in zip(A,R,u))
            q.append(16*(b*h+s))
        yield (A,R),(ep,em,cost,hits,v,w,*q)

def systems():
    for p in (0,1,-1,2,-2):
        L = list(packages(p))
        # Clear denominators once for the two additive Schur costs.
        D = lcm(*(z.denominator for _,r in L for z in r[:2]))
        L = [(A,(int(D*r[0]),int(D*r[1]),*r[2:])) for A,r in L]
        def extend(start,indices,total):
            ep,em,cost,hits,v,w,q,r = total
            if indices and (p*(p-16*v)+16*w-1)%5==0:
                for a in range(1,16,2):
                    if ep>D*(16-a) or em>D*(16+a):
                        continue
                    if 3*(256-a*a-16*cost-3)<4*hits or (a-p+16*v)%5:
                        continue
                    if ((q+(a+16)*bal(p-16)**2)%25 or
                        (r+(a-16)*bal(p+16)**2)%25):
                        continue
                    yield p,a,[L[i][0] for i in indices]
            for i in range(start,len(L)):
                h = L[i][1]
                if cost+h[2]>15 or ep+h[0]>15*D or ep+em+h[0]+h[1]>32*D:
                    continue
                yield from extend(i,indices+(i,),tuple(t+u for t,u in zip(total,h)))
        yield from extend(0,(),(0,)*8)

def kernel(B):
    """Integer null vectors by exact row elimination."""
    n = len(B)
    piv = []
    for i in range(n):
        j = len(piv)
        l = next((t for t in range(j,n) if B[t][i]),None)
        if l is None:
            continue
        B[l],B[j] = B[j],B[l]
        for t in range(n):
            if t!=j and B[t][i]:
                v = [B[j][i]*a-B[t][i]*b for a,b in zip(B[t],B[j])]
                g = gcd(*v) or 1
                B[t] = [a//g for a in v]
        piv.append(i)
    for i in range(n):
        if i in piv:
            continue
        w = [0]*n
        w[i] = lcm(*(B[j][h] for j,h in enumerate(piv)))
        for j,h in enumerate(piv):
            w[h] = -w[i]*B[j][i]//B[j][h]
        g = gcd(*w)
        yield tuple(v//g for v in w)

def assemble(p,a,blocks):
    A = sum((X for X,B in blocks),())
    n = len(A)
    R = [[0]*n for _ in A]
    off = 0
    for X,B in blocks:
        for j,row in enumerate(B):
            R[off+j][off:off+len(X)] = row
        off += len(X)
    M = [1]+[m for m,k,x,y in A]
    d = [1]+[-36*x if abs(x)==1 else 54*x for m,k,x,y in A]
    H = [[a]+[4*m*k for m,k,x,y in A]]
    H += [[4*k]+[8*t for t in row] for (m,k,x,y),row in zip(A,R)]
    flag = 0
    for l in (-16,16):
        for g in kernel([[x-l*(i==j) for j,x in enumerate(row)]
                         for i,row in enumerate(H)]):
            assert all(sum(x*t for x,t in zip(row,g))==l*v for row,v in zip(H,g))
            if sum(t*u*v for t,u,v in zip(M,d,g))%16:
                return
            if g[0]%8:
                flag = max(flag,1)
                if all(m==1 or v%2==0 for m,v,w in zip(M,g,d)):
                    flag = 2
    # Only the order of the rows matters for runtime here.
    order = sorted(range(n),key=lambda i:(
        A[i][0]>1,-sum(R[i][j]*R[j][i] for j in range(n))-int(A[i][1]==1),
        -A[i][1],A[i][0]))
    print(flag,n,p,a)
    for i in order:
        print(*A[i],*(R[i][j] for j in order))
    return n

if __name__=='__main__':
    counts = Counter(assemble(*u) for u in systems())
    print("Systems by orbit count",sorted((k,v) for k,v in counts.items() if k),
          file=sys.stderr)
