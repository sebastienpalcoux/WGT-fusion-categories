"""Positive table of 2-adic valuation 8, with largest prime 13.
The bounds on row costs and the required even contacts hold for every
odd prime q less than 13. All the computations use rational arithmetic.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, lcm


def parts(total, sizes):
    """Nondecreasing lists of allowed sizes of sum at most total."""
    yield ()
    for i, s in enumerate(sizes):
        if s <= total:
            for rest in parts(total-s, sizes[i:]):
                yield (s,) + rest


def data():
    for t in parts(11, (1, 2, 3, 4, 6, 8)):
        if sum(t) not in (3, 7, 11):
            continue
        def room(z):
            return 16-z-sum(s*z//gcd(s,z)**2 for s in t if s%2 or z%2)
        for m in parts(15, [u for u in (3,4,6) if room(u)>=4]):
            if m and 3*(255-16*sum(m)-sum(t)) >= 4*sum(m):
                yield t, m, tuple(room(z)//4 for z in m)


def matrices(m, budget):
    """A nonzero pair has its smallest possible absolute values."""
    n=len(m)
    R=[[0]*n for _ in m]
    capacity=[u-1 for u in budget]
    def visit(i,j):
        if i==n:
            yield tuple(tuple(row) for row in R)
            return
        if j==n:
            yield from visit(i+1,i+1)
            return
        yield from visit(i,j+1)
        u=m[j]//gcd(m[i],m[j])
        v=m[i]//gcd(m[i],m[j])
        if u*v>min(capacity[i],capacity[j]):
            return
        for k in {i,j}:
            capacity[k]-=u*v
        for sign in (-1,1):
            R[i][j],R[j][i]=sign*u,sign*v
            yield from visit(i,j+1)
        R[i][j]=R[j][i]=0
        for k in {i,j}:
            capacity[k]+=u*v
    yield from visit(0,0)


def solve(R, sign):
    """Solve (2I-sign*R)y=1, testing positive semidefiniteness
    in the orbit metric and testing all nonzero pivots at 13.
    A zero pivot requires a zero row including the right-hand side.
    """
    n=len(R)
    A=[[Fraction(2*(i==j)-sign*R[i][j]) for j in range(n)]
       +[Fraction(1)] for i in range(n)]
    for i in range(n):
        p=A[i][i]
        if p<0:
            return
        if p==0:
            if any(A[i][i:]):
                return
            continue
        assert p.numerator%13 and p.denominator%13
        A[i]=[x/p for x in A[i]]
        for j in range(n):
            if j!=i and A[j][i]:
                A[j]=[x-A[j][i]*v for x,v in zip(A[j],A[i])]
    y=[row[-1] for row in A]
    assert all(2*y[i]-sign*sum(R[i][j]*y[j] for j in range(n))==1
               for i in range(n))
    return y


@lru_cache(None)
def eigen(m,R):
    bounds={}
    for sign in (1,-1):
        y=solve(R,sign)
        if y is None:
            return []
        limit=16-2*sum(z*v for z,v in zip(m,y))
        L=lcm(*(v.denominator for v in y))
        bounds[sign]=(limit,2*L,tuple(int(v*L)*sign for v in y))
    out=[]
    for a in range(1,16,2):
        if any(sign*a>h for sign,(h,_,_) in bounds.items()):
            continue
        for sign,(h,g,v) in bounds.items():
            if (h-sign*a).numerator%169==0:
                assert h==sign*a
                assert g%13
                out.append((a,g,v))
    return out


def contacts(m,budget,R,t,g,v,room):
    """One even residual contact of q-free degree. Its vector is B_ji."""
    n=len(m)
    rem=[budget[i]-sum(R[i][j]*R[j][i] for j in range(n))
         for i in range(n)]
    assert min(rem)>=1 and max(rem)<=3
    fixed=all(u in (3,4) or y%2==0 for u,y in zip(m,v))
    many_fixed=2*(1+sum(s for s in t if s%2))>1+sum(t)
    for s in (1,2,3,4,6,8,12,16):
        if 4*s>room:
            break
        rows=[]
        for z,h in zip(m,rem):
            u=z//gcd(s,z)
            rows.append([0,-u,u] if s*u*u//z<=h else [0])
        for B in product(*rows):
            if next((u for u in B if u),0)<=0:
                continue
            rho=sum(s*u*u//z for z,u in zip(m,B))
            if rho>3:
                continue
            num=-8*sum(u*y for u,y in zip(B,v))
            if num%(2*g) or not num%(8*g):
                continue
            A=num//g
            if A%4 and g%8 and (fixed or many_fixed or s%2):
                continue
            if s*A*A>room or s*A*A+64*rho>256:
                continue
            yield s,B,A


def check():
    counts=Counter()
    passed=[]
    for t,m,budget in data():
        counts['partitions']+=1
        for R in matrices(m,budget):
            counts['matrices']+=1
            for a,g,v in eigen(m,R):
                room=256-a*a-16*sum(m)-sum(t)
                if 3*room<4*sum(m):
                    continue
                counts['lifts']+=1
                candidates=list(contacts(m,budget,R,t,g,v,room))
                # For each covered subset retain a cheapest way of covering it.
                cost={0:0}
                for s,B,A in candidates:
                    mask=sum(1<<i for i,u in enumerate(B) if u)
                    for x,w in list(cost.items()):
                        cost[x|mask]=min(cost.get(x|mask,257),w+s*A*A)
                if cost.get((1<<len(m))-1,257)<=room:
                    passed.append((t,m,R,a,g,v,candidates))
    print('Partitions, matrices and lifts',*(counts[k] for k in ('partitions','matrices','lifts')))
    print('Remaining systems',len(passed))
    for record in passed:
        print(*record)
    assert len(passed)==1
    t,m,R,a,g,v,c=passed[0]
    assert (t,m,R,a,g,v)==((1,6),(3,6),((0,0),(0,0)),7,4,(1,1))
    assert sorted(c)==[(6,(0,1),-2),(6,(1,0),-2)]


if __name__=='__main__':
    check()
