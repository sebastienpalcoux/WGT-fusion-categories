#!/usr/bin/env python3
"""The residue three at five, ordinary square of 216000.
Run beside rho-three.cpp with Python 3.9+ and a C++20 compiler.
Rows (a,d,k,u,w,v,n) use a=0,1,2 for S,M,Y and n for multiplicity.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def degree(d,k,A):
    if not d:
        return 0
    for z in (24,48,96,192):
        x=z if (z//3-A*k)%3==0 else -z
        if (x//12-d)%5==0:
            return x
    raise ValueError((d,k,A))


def parse(line):
    it=iter(map(int,line.split()))
    level,A=next(it),next(it)
    sides=tuple([tuple(next(it) for _ in range(5)) for j in range(next(it))]
                for a in range(3))
    assert not list(it)
    return level,A,sides


def psd(a):
    while a:
        p=a[0][0]
        if p<0 or (not p and any(a[0])):
            return False
        if not p:
            a=[r[1:] for r in a[1:]]
            continue
        b=[[p*x-row[0]*y for x,y in zip(row[1:],a[0][1:])] for row in a[1:]]
        g=gcd(*(x for row in b for x in row)) or 1
        a=[[x//g for x in row] for row in b]
    return True


def splits(n,vals,n0,j=0):
    """Group n labels by v. Each count is a multiple of n0."""
    if not n:
        yield ()
        return
    for i in range(j,len(vals)):
        for z in range(n0,n+1,n0):
            for tail in splits(n-z,vals,n0,i+1):
                yield ((vals[i],z),)+tail


def split_v(a,side,req,A):
    if not side:
        if req is None or not req:
            yield ()
        return
    (d,k,u,w,n),*rest=side
    n0=2 if abs(degree(d,k,A))==24 else 1
    cap=(36-n0*k*k)//9-(abs(u)+1)//2-(abs(w)+1)//2
    vals=[v for v in range(-cap,cap+1) if (v-k)%2==0]
    for pack in splits(n,vals,n0):
        req1=None if req is None else req-d*sum(v*m for v,m in pack)
        for tail in split_v(a,rest,req1,A):
            yield tuple((a,d,k,u,w,v,m) for v,m in pack)+tail


def gram(A,R,extra=None):
    """Gram inequality on e0,s,m,1_Y and optionally one extra orbit."""
    n=[1]+[r[-1] for r in R]
    z=[[1]+[0]*len(R)]
    z+=[[0]+[(d or 1)*(a==i) for a,d,*_ in R] for i in range(3)]
    b=[[A-9]+[3*r[2] for r in R]]
    b+=[[sum(3*r[2]*x*r[-1] for r,x in zip(R,z[i+1][1:]))]+
        [9*r[i+3] for r in R] for i in range(3)]
    if extra is not None:
        i,h=extra
        row=[0]*len(n)
        row[i+1]=1
        z.append(row)
        b.append([3*R[i][2]*R[i][-1]]+
                 [9*x*R[i][-1]//r[-1] for r,x in zip(R,h)])
    return psd([[sum(w*(324*a*y-c*d) for w,a,y,c,d in zip(n,r,t,x,v))
                 for r,x in zip(z,b)] for t,v in zip(z,b)])


def profiles(A,sides):
    opts=[]
    for a,side in enumerate(sides):
        req=None if a==2 else sum(r[a+2]*r[-1] for r in sides[2])
        L=list(split_v(a,side,req,A))
        if not L:
            return
        opts.append(L)
    for s,m,y in product(*opts):
        R=s+m+y
        if gram(A,R):
            yield R


@lru_cache(None)
def orbit_sizes(n,n0,k,u,w,v):
    c=abs(v)+(abs(u)+1)//2+(abs(w)+1)//2
    allowed=[m for m in range(n0,n+1,n0)
             if (2**5*3**3*5**2)%m==0 and m*k*k+9*c<=36]

    def part(left,smallest):
        if not left:
            yield ()
            return
        for g in allowed:
            if smallest<=g<=left:
                for tail in part(left-g,g):
                    yield (g,)+tail
    return list(part(n,n0))


def orbits(A,R):
    opts=[]
    for a,d,k,u,w,v,n in R:
        n0=2 if abs(degree(d,k,A))==24 else 1
        opts.append([tuple((a,d,k,u,w,v,m) for m in sizes)
                     for sizes in orbit_sizes(n,n0,k,u,w,v)])
    for pack in product(*opts):
        yield sum(pack,())


def possibilities(R,i):
    """One complete row of H on this base."""
    a,d,k,u,w,v,n=R[i]
    cap=(36-n*k*k)//9
    opts=[[] for _ in range(3)]
    for j,(s,h,*_,b) in enumerate(R):
        g=gcd(b,n)
        cost=b*n//g**2
        if cost<=cap:
            opts[s].append((j,b//g,(h or 1)*b//g,cost))

    def gen(t,z,room,first):
        if not z:
            yield 0,()
        if not room or abs(z)>(1 if t==2 else 2)*room:
            return
        for j in range(first,len(opts[t])):
            index,c,h,cost=opts[t][j]
            if cost>room:
                continue
            for sign in (1,-1):
                for q,pair in gen(t,z-sign*h,room-cost,j+1):
                    yield cost+q,((index,sign*c),)+pair

    rows=[]
    for aa,s0 in gen(0,u,cap-(abs(w)+1)//2-abs(v),0):
        for bb,m0 in gen(1,w,cap-aa-abs(v),0):
            for _,y0 in gen(2,v,cap-aa-bb,0):
                h=[0]*len(R)
                for j,z in s0+m0+y0:
                    h[j]=z
                rows.append(tuple(h))
    return rows


def prune(R,L):
    """Remove rows whose off-diagonal entries have no possible reverse."""
    while True:
        changed=False
        for i,r in enumerate(R):
            for j,s in enumerate(R):
                if i==j:
                    continue
                allowed={row[i]*s[-1] for row in L[j]}
                rows=[h for h in L[i] if h[j]*r[-1] in allowed]
                if not rows:
                    return False
                if len(rows)<len(L[i]):
                    L[i]=rows
                    changed=True
        if not changed:
            return True


def possible(A,R):
    L=[None]*len(R)
    for i in sorted(range(len(R)),key=lambda i:(-R[i][2]*R[i][-1],R[i][5]==0)):
        L[i]=possibilities(R,i)
        if not L[i]:
            return False
    if not prune(R,L):
        return False
    for i,rows in enumerate(L):
        L[i]=[h for h in rows if gram(A,R,(i,h))]
        if not L[i]:
            return False
    return prune(R,L)


def endpoint(A,R):
    """Exact saturation on 3e0+s and the resulting fixed vector."""
    x=[3]+[d if a==0 else 0 for a,d,*_ in R]
    b=[3*(A-9)+sum(3*d*k*n for a,d,k,u,w,v,n in R if a==0)]
    b+=[9*(k+u) for a,d,k,u,w,v,n in R]
    n=[1]+[r[-1] for r in R]
    assert sum(g*(324*a*a-t*t) for g,a,t in zip(n,x,b))==0
    y=[t+18*a for t,a in zip(b,x)]
    assert gcd(*y)==18
    assert all(not y[i] for i,r in enumerate(R,1) if r[0]==2)
    D=[1]+[degree(d,k,A) for a,d,k,*_ in R]
    assert sum(g*(a//18)*t for a,g,t in zip(y,n,D))%27==9


def run():
    counts=Counter()
    with tempfile.TemporaryDirectory() as folder:
        cpp=Path(folder)/'helper'
        flags=['-std=c++20','-O3']
        if '--sanitize' in sys.argv:
            flags+=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
        subprocess.run([os.environ.get('CXX','g++'),*flags,
                        Path(__file__).with_suffix('.cpp'),'-o',cpp],check=True)
        lines=subprocess.check_output([cpp],text=True).splitlines()
    counts['Initial profiles']=len(lines)
    for line in lines:
        level,A,sides=parse(line)
        for r in profiles(A,sides):
            counts['Refined profiles']+=1
            for R in orbits(A,r):
                counts['Orbit lists']+=1
                if possible(A,R):
                    counts['Endpoint tests']+=1
                    endpoint(A,R)
    for key,n in counts.items():
        print(key,n)
    assert list(counts.values())==[3079,2121,92611,29]
    print('No candidate remains.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without the Python -O option.')
    run()
