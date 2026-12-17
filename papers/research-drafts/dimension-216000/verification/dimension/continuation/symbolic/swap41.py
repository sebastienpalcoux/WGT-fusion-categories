"""The remaining pair (41,5). Requires swap37.py and its dependencies."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import prod
from swap37 import det, gram, limits, outside

D=tuple(d for d in range(-400,401) if abs(d)>1 and 400%d==0)
D100=tuple(d for d in D if d%100==0)

def short():
    assert all(sum(s for s,k in A)==15 and (5,1) in A and
               all(k==1 for s,k in A) for A in outside(15,21,5))
    H=[A for A in outside(25,11,5) if 22+sum(s for s,k in A)<=42]
    assert H==[((5,1),(5,1)),((5,1),(5,2))]
    A=H[1]
    F=((5,-2),(-2,2))
    assert list(gram(A,Q(7,5),1))==[F]
    for ep in (-1,1):
        for x,y in limits(A,F,(1,2),ep):
            assert max(abs(x),abs(y))<=Q(31,7)
            assert all((41*j+79-60*ep)%540 for j in range(-4,5))
    print('Sizes 20 and 10 excluded')

def equation(V,m,k):
    """sum V_i b_i=m, b_i in D times a power of 41, -b_i=k_i mod 3."""
    if not V:
        if m==0:yield ()
        return
    assert m!=0
    # First possibility is that every term is divisible by 41.
    if m%41==0:
        for u in equation(V,m//41,tuple(-t for t in k)):
            yield tuple(41*x for x in u)
    # Otherwise specify a unit term (possibly counted more than once).
    for i,v in enumerate(V):
        for d in D:
            if (d+k[i])%3:continue
            for u in equation(V[:i]+V[i+1:],m-v*d,k[:i]+k[i+1:]):
                yield u[:i]+(d,)+u[i:]

def low():
    possible=set()
    for A in outside(6,9,2):
        assert sum(s*k*k for s,k in A)==6
        V=tuple(s*k//2 for s,k in A)
        for b in equation(V,-39,tuple(k for s,k in A)):
            if any(x%2 for x in b) and any(x%5 for x in b):
                assert A==((2,1),)*3
                possible.add(tuple(sorted(b)))
    assert possible=={(-205,2,164),(-40,-4,5),(-25,-16,2),(-25,-10,-4)}
    for b in possible:
        S=[x for x in b if x%5]
        if len(S)==1:assert (1+82*S[0])%9
        else:assert all((1+82*x)%9 for x in b)
    n=0
    for x,y,z in product((-4,-1,2,5),repeat=3):
        F=((3-x-y,x,y),(x,3-x-z,z),(y,z,3-y-z))
        if any(sum(t*t for t in r)>30 for r in F):continue
        if det(tuple(tuple(t-6*(i==j) for j,t in enumerate(r)) for i,r in enumerate(F))):continue
        assert any(all(t==6*(i==j)-1 for j,t in enumerate(r)) for i,r in enumerate(F))
        n+=1
    print('Cost 6',len(possible),'degree triples and',n,'exterior matrices')

def roots():
    for A in outside(12,9,2):
        w=sum(s*k*k for s,k in A)
        assert w in (6,12)
        for s,k in A:
            # Check all possible unequal sums to a pair of four-orbits in I.
            for x in range(-12,13):
                y=-4*k-x
                if s*x%4 or s*y%4 or (x-k)%3 or (y-k)%3:continue
                if s*(4*k*k+x*x+y*y)<=144 and x!=y:
                    assert (s,k)==(4,1) and sorted((x,y))==[-5,1]
        if w==12:
            for F in gram(A,3,0):yield A,F
    # In the exceptional split case combine the two outside four-orbits,
    # generate their square and then duplicate the rows and halve columns.
    for C in (((1,2),), ((2,1),(2,1)), ((4,1),)):
        A=C+((8,1),)
        for F in gram(A,3,0):
            if any(r[-1]%2 for r in F):continue
            H=tuple(r[:-1]+(r[-1]//2,)*2 for r in F)
            yield C+((4,1),)*2,H+(H[-1],)

@lru_cache(None)
def perm(A):
    return [p for p in permutations(range(len(A))) if tuple(A[i] for i in p)==A]

def relabel(F,p):
    return tuple(tuple(F[i][j] for j in p) for i in p)

def bounded(A,F,Z):
    # For (F-3I-27 diag(h))b=39 k, bound W/1599 at reciprocal corners.
    v=tuple(s*k//2 for s,k in A)
    def pair(H):
        B=tuple(tuple(x-(3+27*H[i])*(i==j) for j,x in enumerate(r)) for i,r in enumerate(F))
        C=tuple((k,)+r for (s,k),r in zip(A,B))
        t=prod(h or 1 for h in H)
        return det(B)*t,-det(((0,)+v,)+C)*t
    vals=[pair(H) for H in product(*[(0,) if i in Z else (1,-1) for i in range(len(A))])]
    return ((all(d>0 for d,n in vals) or all(d<0 for d,n in vals)) and
            all(abs(n)<=60*abs(d) for d,n in vals))

def lift(A,F,Z,counts):
    n=len(A)
    v=tuple(s*k//2 for s,k in A)
    K=tuple(k for s,k in A)
    L=tuple(tuple(x-3*(i==j) for j,x in enumerate(r)) for i,r in enumerate(F))

    @lru_cache(None)
    def candidates(U,H,par,c):
        """Digits on unassigned columns U, with residual c mod 41 on rows H."""
        choices=[(0,)+tuple(d for d in (D100 if j in Z else D)
                           if (d*par+K[j])%3==0) for j in U]
        # Meet in the middle on the equations Z, then check the unfilled rows.
        m=len(U)//2
        table={}
        for x in product(*choices[:m]):
            key=tuple(sum(L[i][j]*b for j,b in zip(U,x))%41 for i in Z)
            table.setdefault(key,[]).append(x)
        out=[]
        for y in product(*choices[m:]):
            key=tuple((c[t]-sum(L[i][j]*b for j,b in zip(U[m:],y)))%41 for t,i in enumerate(Z))
            for x in table.get(key,()):
                z=x+y
                if all(w or j in Z or
                       (c[H.index(j)]-sum(L[j][k]*b for k,b in zip(U,z)))%41==0
                       for j,w in zip(U,z)):
                    out.append(z)
        return tuple(out)

    def visit(U,b,e,must=False):
        counts['nodes']+=1
        if not U:
            counts['assigned']+=1
            if not (any(x%2 for x in b) and any(x%5 for x in b)):return
            if (41*sum(x*y for x,y in zip(b,v))+399)%5400:return
            counts['residue']+=1
            assert any((sum(x*y for x,y in zip(b,r))-39*k)%(27*t)
                       for t,k,r in zip(b,K,L)), (A,F,Z,b)
            return
        H=Z+tuple(i for i in U if i not in Z)
        C=tuple(39*K[i]-sum(a*x for a,x in zip(L[i],b)) for i in H)
        assert all(c%(41**e)==0 for c in C)
        if not any(C) and not must:
            counts['free']+=1
            for h in range(90):visit(U,b,e+h,True)
            return
        c=tuple((x//(41**e))%41 for x in C)
        for z in candidates(U,H,(-1)**e,c):
            if must and not any(z):continue
            a=list(b)
            for i,d in zip(U,z):a[i]=d*41**e
            R=tuple(i for i,d in zip(U,z) if not d)
            if not R and any(sum(x*y for x,y in zip(a,L[i]))!=39*K[i] for i in Z):continue
            visit(R,a,e+1)
    visit(tuple(range(n)),[0]*n,0)

def high():
    assert pow(41,90,10800)==1
    assert not any((41*i+399)%5400==0 for i in range(-60*39,60*39+1))
    seen=set()
    counts=Counter()
    for A,F in roots():
        counts['matrices']+=1
        if (A,F) in seen:continue
        seen.update((A,relabel(F,p)) for p in perm(A))
        counts['unique']+=1
        P=[p for p in perm(A) if F==relabel(F,p)]
        for h in product((0,1),repeat=len(A)):
            if sum(h)<2 or any(h>tuple(h[i] for i in p) for p in P):continue
            Z=tuple(i for i,x in enumerate(h) if x==0)
            counts['patterns']+=1
            if bounded(A,F,Z):continue
            counts['lift']+=1
            lift(A,F,Z,counts)
    print('Cost 12',dict(counts))

def verify():
    if not __debug__:raise RuntimeError('Enable assertions.')
    short()
    low()
    high()

if __name__=='__main__':verify()
