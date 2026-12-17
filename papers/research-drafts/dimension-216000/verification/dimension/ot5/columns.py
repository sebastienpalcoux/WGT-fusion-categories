"""Neutral high columns at ternary exponent five in a block containing ternary units.
The column vector w below is twice the orbit mean of the
normalized signed column K_H/3 on neutral lows.
"""
from itertools import product, permutations

def partitions(n,options=(1,2,3,6)):
    if not n: yield ()
    for i,s in enumerate(options):
        if n>=s:
            for a in partitions(n-s,options[i:]):
                yield (s,)+a

def low_orbits(n,mixed=False):
    if mixed:
        yield from partitions(n)
        return
    for a in partitions(n-1):
        yield (1,)+a

def dot(a,b,s):
    return sum(i*j*h for i,j,h in zip(a,b,s))

def psd(A):
    if not A:return True
    a,*r=A[0]
    if a<0:return False
    B=[x[1:] for x in A[1:]]
    if not a:
        return not any(r) and psd(B)
    return psd([[a*x-u*v for x,v in zip(y,r)] for y,u in zip(B,r)])

def options(s,mixed):
    for t in ((1,2,3,6) if mixed else (1,2)):
        for u in product(*[(-4,2) if t%2 or m%2 else (-4,-1,2) for m in s]):
            if t*dot(u,u,s)>36: continue
            if sum(m for x,m in zip(u,s) if x==-1)>6: continue
            yield (t,u)

def valid(s,U):
    return psd([[(36*t if i==j else 0)-t*r*dot(u,v,s) for j,(r,v) in enumerate(U)] for i,(t,u) in enumerate(U)])

def lists(s,mixed):
    def rec(U,opts):
        if U:yield U
        for i,x in enumerate(opts):
            if valid(s,U+(x,)):
                yield from rec(U+(x,),opts[i:])
    return rec((),list(options(s,mixed)))

def canonical(s,U):
    # Permute rows of equal orbit lengths, including the vacuum.
    def key(U):
        return tuple(t for t,u in U),tuple(sorted(zip(s,zip(*(u for t,u in U)))))
    k=key(U)
    return min([k]+[key(X) for X in permutations(U) if tuple(t for t,u in X)==k[0]])

def classes(s,mixed):
    seen=set()
    for U in lists(s,mixed):
        k=canonical(s,U)
        if k not in seen:
            seen.add(k)
            yield U
