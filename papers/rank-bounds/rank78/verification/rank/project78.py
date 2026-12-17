"""Finite exponent projection for sparse-prime profiles."""
from functools import cache
from math import prod
from itertools import product,combinations_with_replacement
from collections import defaultdict

def size(n,p):
    assert n>0
    a=0
    while n:
        a+=1
        n//=p
    return a

def barrier(p,B):
    i=2
    while p**i<B:
        i+=1
    return 2*i-1

def residues(p,f,c,a):
    for n in range(f,c+1):
        for inds in combinations_with_replacement(range(a-1),n-1):
            yield 1+sum(p**(2*i) for i in inds)

def ceiling(z,W,J,u):
    return min(size((z*(W//q)*j)**t//q**t+1,u) for q,j in J for t in [(q-1)//j-1])

def allowed(W,J,es,a,b):
    M=W*2**a*3**b
    return all((j*(M//x//q))**t>q**t*x for q,j in J for t in [(q-1)//j-1] for x in (2**a,3**b,*es))

@cache
def project(J,P,U,V):
    """J=((q,j),...), P=((p,f,C,E),...). E is the excluded valuation threshold."""
    assert J and P and U>=2 and V>=2
    out=set()
    d=prod(q for q,j in J)
    for v in product(*(range(2,(E+1)//2) for p,f,C,E in P)):
        es=tuple(2*i-1 for i in v)
        powers=tuple(p**e for (p,_,_,_),e in zip(P,es))
        W=d*prod(powers)
        A=max(U,ceiling(3**(V-1),W,J,2))
        B=max(V,ceiling(2**(U-1),W,J,3))
        h=defaultdict(list)
        for a in range(2,A):
            z=pow(2,-a,W)
            for y in (z,-z%W):h[y].append(a)
        constant=sum(j*(W//q) for q,j in J)
        for digits in product(*(residues(p,f,C,i) for (p,f,C,E),i in zip(P,v))):
            r=(constant+sum(c*(W//u) for c,u in zip(digits,powers)))*9%W
            for b in range(2,B):
                for a in h.get(r,()):
                    if a>=U and b>=V:continue
                    if allowed(W,J,powers,a,b):out.add((a,b,*es))
                r=3*r%W
    return tuple(sorted(out))

