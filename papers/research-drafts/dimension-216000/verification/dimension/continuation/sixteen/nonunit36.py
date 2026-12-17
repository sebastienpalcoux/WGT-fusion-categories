#!/usr/bin/env python3
"""Ratios for noncritical marks at the square of 216000."""
from collections import Counter
from itertools import combinations_with_replacement, product

D=sorted((-2)**i*(-5)**j for i,j in product(range(7),range(4))
         if i+j and (i,j)!=(1,0))
targets=(4,-8)


def two(x):
    return x & -x


def apply(B,x):
    return tuple(sum(u*v for u,v in zip(row,x)) for row in B)


def shapes():
    """Neutral parameters, lengths, ratios, signed compression, active tests."""
    for a in targets:
        yield (a,),(1,),(-3,),((-1,),),[]
        yield (a,),(2,),(-3,),((-1,),),[]
        for c in D:
            if not (a-c)%(3*a):
                yield (a,a),(1,2),(1+2*c//a,1-c//a),((1,2),(1,2)),[(1,-1,c)]
    for a,b in combinations_with_replacement(D,2):
        if not set(targets)&{a,b} or (a+2*b)%(3*a) or (b+2*a)%(3*b):
            continue
        for l in (1,2):
            yield (a,b),(l,l),(-1-2*b//a,-1-2*a//b),((1,-2),(-2,1)),[(1,1,-a-b)]
    for m in (3,4):
        B=tuple(tuple(3*(i==j)-1 for j in range(m)) for i in range(m))
        for c in D:
            L=[a for a in D if not (a-c)%(3*a)]
            for a in combinations_with_replacement(L,m):
                if not set(a)&set(targets) or sum(a)!=(m-3)*c:
                    continue
                yield a,(1,)*m,tuple(1-c//x for x in a),B,[(-1,)*m+(c,)]
    for u in D:
        for v,w in combinations_with_replacement(D,2):
            if not {u,v,w}&set(targets):
                continue
            c=v+w-u
            if c not in D or 2*(v+w)%u or (u-w)%(3*v) or (u-v)%(3*w):
                continue
            B=((1,2,2),(1,2,-1),(1,-1,2))
            yield (u,v,w),(1,2,2),(1+2*c//u,1-c//v,1-c//w),B,[(1,-1,-1,c)]


def marked():
    for a,l,r,B,R in shapes():
        choices=[(0,1) if y%2 and (x in targets or (not x%5 and two(x)<=8))
                 else (0,) for x,y in zip(a,r)]
        for m in product(*choices):
            if not any(z and x in targets for z,x in zip(m,a)):
                continue
            if any(z and x in targets and y%5==1 for z,x,y in zip(m,a,r)):
                continue
            cost=sum((5 if x in targets else 1)**2*two(x)**2*b*z
                     for x,b,z in zip(a,l,m))
            if cost>=2304:
                continue
            p=tuple(x*z for x,z in zip(a,m))
            w=apply(B,p)
            if any(u%two(x) or (b and (u//two(x))%2==0)
                   for x,u,b in zip(a,w,m)):
                continue
            if any(apply([row[:-1]],p)[0]%two(row[-1]) for row in R):
                continue
            yield a,l,tuple(y%5 for y in r),B,m


def check():
    counts=Counter()
    for a,l,r,B,m in marked():
        assert all(x in targets for x,b in zip(a,m) if b)
        assert all(b or not y for y,b in zip(r,m))
        marked_rows=[i for i,b in enumerate(m) if b]
        H={tuple(sum(v*x for v,x,y in zip(B[i],a,r) if y==q)
                 *pow(3*a[i],-1,5)%5 for q in (2,3,4)) for i in marked_rows}
        assert len(H)==1
        h=next(iter(H))
        if len(set(r[i] for i in marked_rows))==1:
            assert (r[marked_rows[0]],h) in [(2,(3,0,0)),(3,(0,2,0))]
            counts['equal']+=1
            continue
        i,j=sorted(marked_rows,key=lambda i:l[i])
        assert (l[i],l[j])==(1,2) and a[i]==a[j]==4
        assert all((B[k][i],B[k][j])==(1,2) for k in (i,j))
        key=(r[i],r[j],h)
        if key in [(2,3,(2,4,0)),(4,2,(4,0,2))]:
            counts['paired']+=1
        else:
            assert key in [(0,4,(0,0,4)),(3,0,(0,2,0))]
            counts['mixed']+=1
    print('Neutral lists with marks:',dict(counts))


if __name__=='__main__':
    check()
