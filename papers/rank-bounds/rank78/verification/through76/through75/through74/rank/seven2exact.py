"""Exponent lifts for a doubled seven packet on 2357."""
from math import prod,gcd
from itertools import product
from functools import lru_cache
from collections import defaultdict
from double7 import terms
from sevenrare import centered,L
P=(2,3,5)
def initial():
    for u in range(3):
        odd, five, three = [terms(p,q,1+(i==u))for i,(p,q)in enumerate(((3,5),(2,5),(2,3)))]
        for x,y in product(odd,five):
            z=centered(1-x-y)
            if z in three:
                for (b,c),(i,v),(j,w)in product(odd[x],five[y],three[z]):
                    yield u,((0,b,c),(i,0,v),(j,w,0))
@lru_cache(maxsize=None)
def modulus(n):
    def threshold(p):
        k=2 if p==2 else 1
        m=n
        while not m%p:
            m//=p
            k+=1
        return k
    tr=tuple(map(threshold,P))
    M=prod(p**a for p,a in zip(P,tr))*gcd(*(p**n-1 for p in P))
    assert M%7==0 and all((pow(p,n+a,M)-pow(p,a,M))%M==0 for p,a in zip(P,tr))
    return M,tr

def step(row,m,n):
    u,U=row
    D,old=modulus(m)
    M,tr=modulus(n)
    assert M%D==n%m==0
    def options(t,i):
        def choices(j,x):
            if x<old[j]:return(x,)
            return range(x,n+tr[j],m)
        data=defaultdict(list)
        v=prod(pow(p,a,7) for p,a in zip(P,t))
        sign=1 if (1+(u==i))*v%7==6 else -1
        assert sign*(1+(u==i))*v%7==6
        for t0 in product(*(choices(j,x)for j,x in enumerate(t))):
            y=sign*prod(pow(p,a,M)for p,a in zip(P,t0))
            data[y%M].append(t0)
        return data
    A,B,C=[options(t,i)for i,t in enumerate(U)]
    for a,b in product(A,B):
        c=(1-a-b)%M
        if c in C:
            for V in product(A[a],B[b],C[c]):yield u,V

def verify():
    assert modulus(36)[0]==L
    S=list(initial())
    assert len(S)==111
    m=36
    for n,total in ((180,5),(360,4),(720,15),(2160,7),(4320,3),(8640,7),(17280,2)):
        S=[v for t in S for v in step(t,m,n)]
        assert len(S)==total
        m=n
    assert set(S)=={
        (0,((0,5,1),(3,0,3),(3,3,0))),
        (0,((0,11,1),(3,0,3),(15,3,0)))}
    assert modulus(m)[1][0]>3 and modulus(m)[1][1]>3
    print("Seven doubled on 2357     111 5 4 15 7 3 7 2    survivors 0")

if __name__=="__main__":
    verify()
