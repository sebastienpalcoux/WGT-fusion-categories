"""Even neutral labels in a mixed block at dyadic valuation seven."""
from itertools import product,permutations,combinations_with_replacement as multisets
from collections import Counter
from functools import lru_cache
from math import isqrt

F=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
I=((1,0,0),(0,1,0),(0,0,1))
E=tuple(2 for _ in range(3))
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def mul(A,B):
    return tuple(tuple(dot(a,b)for b in zip(*B))for a in A)
def perm(A,p,s=1):
    return tuple(tuple(s*A[i][j]for j in p)for i in p)
def sub(A,B):
    return tuple(tuple(a-b for a,b in zip(u,v))for u,v in zip(A,B))
def Id(n):
    return ((n,0,0),(0,n,0),(0,0,n))
def psd(G):
    a,b,c=G[0];_,d,e=G[1];_,_,g=G[2]
    if min(a,d,g,a*d-b*b,d*g-e*e,a*g-c*c)<0:return False
    return a*d*g+2*b*c*e-a*e*e-b*b*g-c*c*d>=0
def scale(G,s,t=1):
    return tuple(tuple(s*a//t for a in u)for u in G)
def outer(u,n=1):
    return tuple(tuple(n*x*y for x in u)for y in u)
def matrixA():
    for a,b,c in product(range(-4,5),repeat=3):
        if (a+b+c)%2 or a>b or b>c:continue
        for d,e,f in product(range(-4,5),repeat=3):
            A=((a,d,e),(d,b,f),(e,f,c))
            if any(sum(row)%2 for row in A):continue
            if sum(map(sum,A))%4!=2:continue
            G=sub(Id(16),mul(A,A))
            if any(v%2 for row in G for v in row):continue
            if not psd(G):continue
            if any(perm(A,p,s)<A for p in permutations(range(3))for s in (1,-1)):continue
            yield A,scale(G,1,2)
low_options=([(u,1)for u in F]+[(u,r)for u in I for r in (1,2,4)]
                 +[(tuple(2*x for x in u),1)for u in I])
wild_options=[(u,n)for n,arr in (
    (1,I+F+tuple(tuple(2*x+y*z for x,z in zip(u,v))for u,v in permutations(I,2)for y in (1,-1))),
    (2,I+F),(4,I+tuple(tuple(2*x for x in u)for u in I)),(8,I))for u in arr]
@lru_cache(None)
def wild(G):
    # Form sum r w w^t=G, allowing decompositions into arbitrarily many rows.
    if not any(any(x) for x in G):return True
    for u,n in wild_options:
        A=sub(G,outer(u,n))
        if psd(A) and wild(A):
            return True
    return False
def allstarts(A,G):
    def rec(g,u=(),start=0):
        if wild(g):
            yield A,u,g
        for i in range(start,len(low_options)):
            v,r=low_options[i]
            t=sub(g,outer(v,2*r))
            if psd(t):yield from rec(t,u+((v,r),),i)
    yield from rec(G)
def trials():
    for A,G in matrixA():
        yield from allstarts(A,G)
if __name__=='__main__':
    print(len(list(matrixA())),flush=True)
    C=Counter()
    for A,U,G in trials():
        C[(len(U),sum(x[i]for i,x in enumerate(G))==0)]+=1
    print(C,sum(C.values()),wild.cache_info())

