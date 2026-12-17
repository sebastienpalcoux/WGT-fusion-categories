"""Final ternary tests at the unrestricted primes 37 and 41.
Uses swap.py and its dependencies. All comparisons are exact.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm, prod
import swap as base

# Shifted vacuum entry and merged (size, signed degree) list.
# Values give the rows of the compressed matrix off the vacuum.
a37=(4, ((6,-200),(8,400)))
b37=(4, ((6,-56),(6,784)))
a41=(-5, ((8,-200),))
b41=(-5, ((8,784),))
seed={
    (37,5): {a37:((1,3,-4),(1,-3,2))},
    (37,7): {b37:((1,3,-3),(1,-3,3))},
    (41,7): {b41:((1,2),)},
    (41,5): {a41:((1,2),),
             (1,((8,400),)):((1,-1),),
             (4,((8,400),)):((1,2),),
             (1,((20,400),)):((1,2),),
             (1,((10,-20),)):((1,4),)},
}

def initial(p,r):
    deg=sorted((x*y,min(x,y)) for x,y in product((2,4,8,16),(r,r*r)))
    cap=dict(deg)
    counts=[0,0]
    seen=set()
    for I in base.b.orbits(p,deg):
        t=sum(m for m,d,k in I)
        if t+1+base.minR(r)>36:continue
        sizes=[base.eligible(p,m,cap[d]) for m,d,k in I]
        if not all(sizes):continue
        must=any(k%2 for m,d,k in I)
        f=sum(m for (m,d,k),w in zip(I,sizes) if w==[1])
        if f+t+2+base.minR(r)+int(must)>42:continue
        room=36-sum(m*k*k for m,d,k in I)-base.minR(r)-int(must)
        for a in (1,-2,4,-5):
            if a*a>room:continue
            for T in base.b.restricted(p,I,a):
                counts[0]+=1
                if next(base.outer(p,I,a,T,r,cap),None) is None:continue
                counts[1]+=1
                assert all(abs(k)==1 for m,d,k in I)
                D=sorted(set(d*k for m,d,k in I))
                idx=[[j for j,(m,d,k) in enumerate(I) if d*k==d0] for d0 in D]
                groups=tuple((sum(I[j][0] for j in J),d) for d,J in zip(D,idx))
                key=(a,groups)
                seen.add(key)
                for J,want in zip(idx,seed[p,r][key]):
                    for i in J:
                        row=tuple(sum(T[i+1][j+1]*I[i][2]*I[j][2] for j in H) for H in idx)
                        assert (1,)+row==want
                if key in (a37,b37,a41,b41):
                    for J in idx:
                        if len(J)>1:
                            assert [I[j][0] for j in J]==[4,4]
    assert seen==set(seed[p,r])
    print('Initial',p,r,*counts,'merged',len(seen),flush=True)

def outside(W,G,h):
    # W squared capacity, G number of labels already counted,
    # h divides the product of each orbit size and its coupling.
    options=[(s,k) for s in range(1,W+1) for k in (1,2,4,5)
             if s*k*k<=W and s*k%h==0]
    def rec(A,start,rem,N):
        if len(A)>=2 and N%3==0:yield tuple(A)
        for j in range(start,len(options)):
            s,k=options[j]
            if s*k*k<=rem:yield from rec(A+[(s,k)],j,rem-s*k*k,N+s)
    yield from rec([],0,W,G)

def no_split(A,total,other):
    # A group of eight replaced by two fours. Exterior sums on the group
    # are total * k and the other known squared cost is other * s * k^2.
    for s,k in A:
        for a in range(-12,13):
            b=total*k-a
            if any(z*s%4 or (z-4*k)%3 for z in (a,b)):continue
            lower=other*s*k*k+Q(s*(a*a+b*b),4)+int(s%3!=0)
            if lower<=36:assert a==b

def gram(A,t,g):
    # Fk=gk, F^2=36I-t k k^T diag(s).
    n=len(A)
    s,k=zip(*A)
    assert sum(u*v*v for u,v in A)*t==36-g*g
    L=lcm(*s,t.denominator)
    def gen(V):
        i=len(V)
        if i==n:
            yield tuple(V)
            return
        def row(j,w,b,c):
            if j==n:
                if b or c:return
                if all(sum(w[j]*r[j]*s[i]*(L//s[j]) for j in range(n))==-t*s[i]*k[i]*k[h]*L for h,r in enumerate(V)):
                    yield from gen(V+[tuple(w)])
                return
            z=isqrt(b*s[j]//(L*s[i]))
            for x in range(-z,z+1):
                if (x-s[j]*k[j]*k[i])%3 or x*s[i]%s[j]:continue
                if j<i and x*s[i]!=V[j][i]*s[j]:continue
                yield from row(j+1,w+[x],b-x*x*s[i]*(L//s[j]),c-x*k[j])
        yield from row(0,[],int((36-t*s[i]*k[i]**2)*L),g*k[i])
    yield from gen([])

@lru_cache(None)
def det(A):
    if not A:return 1
    return sum((-1)**i*x*det(tuple(r[:i]+r[i+1:] for r in A[1:])) for i,x in enumerate(A[0]) if x)

def limits(A,F,v,eps):
    # Solve (eps F-3I-27 diag(h)) x = -eps k, bounding v^T x.
    s,k=zip(*A)
    n=len(A)
    def pair(H):
        B=tuple(tuple(eps*x-(3+27*H[i])*(i==j) for j,x in enumerate(row)) for i,row in enumerate(F))
        C=tuple((-eps*y,)+r for y,r in zip(k,B))
        return det(B),-det(((0,)+tuple(v),)+C)
    for Z in product((0,1),repeat=n):
        vals=[tuple(q*prod(h or 1 for h in H) for q in pair(H)) for H in product(*[(1,-1) if u else (0,) for u in Z])]
        if min(t for t,m in vals)<=0<=max(t for t,m in vals):
            if not any(Z):
                assert eps==-1 and all(sum(r)==-3 for r in F)
                # left kernel of -F-3I has entries s_i, not orthogonal to k
                continue
            assert sum(Z)==1
            a,b=pair((0,)*n)
            c,d=pair(Z)
            c-=a
            d-=b
            assert 3*a==5*c and 3*b==-4*c and d==c and c
            # Ratio (3h-4)/(3h+5), h=-2 gives 10 and otherwise [-7/2,13/4].
            yield Q(10),Q(10)
            yield -Q(7,2),Q(13,4)
        else:
            z=[Q(m,t) for t,m in vals]
            yield min(z),max(z)

def tail(label):
    a,groups=label
    seven=(label==b37)
    if a==4:
        first,D=[d for m,d in groups]
        W=36-16-sum(m for m,d in groups)
        G=1+sum(m for m,d in groups)
        root=1-sum(m*d//2 for m,d in groups)
        t,g=Q(G+3,4),-4+(G-1)//2
        h=2
        signs=(-1,)
        mod=27*(784 if seven else 200)
        residue=4873 if seven else -2799
    else:
        D=groups[0][1]
        W,G,t,g,h=3,9,Q(9),-3,1
        signs=(1,-1)
        root=1+8*D
        mod=27*abs(D)//2
    cases=records=checks=0
    for A in outside(W,G,h):
        assert sum(s*k*k for s,k in A)==W
        if label==a37:no_split(A,-4,Q(5,2))
        if label in (a41,b41):no_split(A,8,Q(1))
        cases+=1
        v=tuple(s*k//h for s,k in A)
        for F in gram(A,t,g):
            records+=1
            for eps in signs:
                if a==-5:residue=-1-(2-3*eps)*D
                for lo,hi in limits(A,F,v,eps):
                    checks+=1
                    x,y=sorted((root*lo,root*hi))
                    if a==-5:assert max(abs(x),abs(y))<=Q(7,3)*abs(root)
                    if label==a37:assert max(abs(x),abs(y))<=abs(root)
                    if label==b37:assert x==y==10*root or max(abs(x),abs(y))<=Q(7,2)*abs(root)
                    assert x>residue-5*mod and y<residue+5*mod
                    for l in range(-4,5):
                        d=residue+l*mod
                        if not x<=d<=y:continue
                        if a==-5:
                            assert d%41
                        else:
                            assert seven and d==4873
    print('Tail',label,cases,records,checks)

def verify():
    if not __debug__:raise RuntimeError('Enable assertions.')
    for p,r in seed:
        initial(p,r)
    for label in (a37,b37,a41,b41):tail(label)

if __name__=='__main__':verify()
