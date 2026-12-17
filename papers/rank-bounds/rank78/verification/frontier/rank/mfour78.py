"""Four fours, at least five prime factors, no edges other than 6."""
from fractions import Fraction as F
from math import prod
from functools import cache
import release
from project78 import project
from means78 import exclusion as means
from powers78 import cases as large_cases

w=F(1,64)
def cost(b):
    return w-F(1,b*b)

def covers(x):
    return x.m==4 and len(x.S)>=5 and x.edges<={6}

def allowance(x):
    """After vacuum, fours, complete packets, three small hits, high exponents."""
    a,b=x.low[:2]
    bonus=w-F(2,729**2) if (a>=17 or b>=11) else F()
    return (F(1,10**8)+F(4,16)+sum(F(j,q) for q,j in x.J.items())
            +(72-sum(q*j for q,j in x.J.items()))*w-1-3*cost(20)-bonus)

def powercap(x,p):
    assert p in x.sparse and 3 in x.S
    budget=allowance(x)-sum(((q-1)*x.digit[x.S.index(q)]+1)*cost(q*q)
                             for q in x.sparse if q!=p)
    return int(budget//cost(p*p))

def bound(x,p):
    return min(p-1,(powercap(x,p)-1)//(p-1))

def exclusion(x):
    if not covers(x) or 3 not in x.S:return
    J,S,P=x.J,x.S,x.sparse
    if len(S)==5 and J in ({5:1,11:1,13:2},{5:1,11:1,19:1},{5:1,13:1,17:1}):
        return 'threeq78'
    if S==(2,3,7,11,13) and J=={7:1,11:1,13:1}:return 'sign7q78'
    if S==(2,3,5,7,11) and J=={5:1,7:2} and P=={11}:return 'double71178'
    if S in ((2,3,5,7,11),(2,3,5,7,13),(2,3,5,7,17),(2,3,5,7,11,13)):
        if J.get(7)==2 and all(p in J for p in S[4:]):return 'mixtriple77'
    if S==(2,3,5,11,17) and J=={5:1,11:1,17:1}:return 'five1117'
    if S==(2,3,5,7,13) and J=={5:1,7:2} and P=={13}:return 'double71377'
    if x.dense!=1:return
    if any(x.digit[S.index(p)]>bound(x,p) for p in P):return 'digit478'
    if S==(2,3,5,7,11,17) and J=={5:1,7:2,11:1} and P=={17} and bound(x,17)==1:
        return 'singleshort478'
    if S==(2,3,5,11,13) and J=={5:1,11:1} and P=={13} and bound(x,13)==1:
        return 'singleshort478'
    if S==(2,3,5,7,13,17) and J=={5:1,7:2,13:1} and P=={17} and bound(x,17)==1:
        return 'power478'
    if x.exact:return means(x)

CUTS=(
    (5,11,{7:2},2,3,120,120),
    (5,13,{7:1},1,2,120,120),
    (13,0,{5:1,7:1},2,2,120,120),
    (7,17,{5:1},1,1,120,120),
)+release.CUTS

def rectangle(x):
    # The two single digits in the 7,13 pair are also used when 3 is isolated.
    if not x.edges and not (x.J=={5:1} and x.sparse=={7,13}):return
    for p,q,J,f,C,U,V in CUTS:
        if x.J!=J or x.sparse!=({p,q} if q else {p}):continue
        if x.digit[x.S.index(p)]<f:continue
        assert bound(x,p)<=C and (not q or bound(x,q)<=1),(x.row,p,q,C)
        release.check(p,q,tuple(J.items()),f,C,U,V)
        return U,V

def split_digit(x):
    J,P=x.J,x.sparse
    if J=={5:1} and P=={7,13}:return 7
    if x.edges!={6}:return
    if J=={7:1,13:1} and P=={5}:return 5
    if J in ({5:1,17:1},{5:1,11:1,13:1}) and P=={7}:return 7

def rounded(x):
    p=split_digit(x)
    a,b=x.low[:2]
    uv=rectangle(x)
    if uv:
        U,V=uv
        pairs=((U,b),(a,V)) if a<U and b<V else ((a,b),)
    else:pairs=((a,b),)
    for i,j in pairs:
        row=list(x.row)
        row[x.start:x.start+2]=i,j
        yield tuple(row)
        if p and x.digit[x.S.index(p)]==1:
            row[x.start+len(x.S)+x.S.index(p)]=2
            yield tuple(row)

def raise_lows(x,updates,exact=False):
    result=list(x.row)
    for p,n in updates.items():
        i=x.start+x.S.index(p)
        if exact:assert n>=result[i]
        result[i]=max(n,result[i])
    if exact:result[-1]=1
    return tuple(result)

def project_rows(x,P):
    """P records (prime,lower digit sum,upper digit sum,excluded valuation)."""
    U,V=40,26
    assert x.sparse=={p for p,*_ in P}
    a,b=x.low[:2]
    yield raise_lows(x,{2:U,3:V})
    for a1,b1,*es in project(tuple(x.J.items()),P,U,V):
        if a1<a or b1<b or any(e<x.low[x.S.index(p)] for (p,*_),e in zip(P,es)):continue
        t=raise_lows(x,{2:a1,3:b1,**{z[0]:e for z,e in zip(P,es)}},True)
        if not means(type(x)(t)):yield t

def refine(x):
    if x.edges!={6} or x.exact or not x.J:return (x.row,)
    P=x.sparse
    if len(P)==1 and max(x.J.values())<=2:
        p,=P
        a,b=x.low[:2]
        f=x.digit[x.S.index(p)]
        C=1 if f==1 and split_digit(x)==p else bound(x,p)
        if C<1:return (x.row,)
        K=prod(x.J)
        for q,L,N in large_cases:
            if p==q and K==L and C<=(3 if K==91 else 4):
                assert 1<=f<=C<p,(x.row,p,C)
                return tuple(project_rows(x,((p,f,C,N),)))
    if (x.J=={5:1} and P=={7,13} and x.digit[3]==1) or (
            x.J in ({5:1,7:1},{5:1,7:2}) and P=={11,13}):
        return (raise_lows(x,{2:60,3:38}),
                raise_lows(x,{p:{7:21,11:17,13:15}[p] for p in P}))
    if x.J=={7:2} and P=={5,13}:
        f=x.digit[2]
        assert bound(x,5)<=3 and bound(x,13)<=1
        return (*project_rows(x,((5,f,3,9),(13,1,1,7))),
                raise_lows(x,{5:9}),raise_lows(x,{13:7}))
    return (x.row,)

def split(x):
    if not covers(x) or 3 not in x.S or x.dense!=1 or x.exact:return
    out=tuple(dict.fromkeys(t for row in rounded(x) for t in refine(type(x)(row))))
    assert out
    if out!=(x.row,):return out

def verify():
    assert 2*(cost(729)+cost(6))+cost(12)==w-F(2,729**2)
    assert 2*cost(729)>w-F(2,729**2) and cost(2**16)>w-F(2,729**2)
    assert F(20008,10**5)+4*w-F(624,10**5)<5*cost(25)+12*cost(125)
    assert F(20008,10**5)+4*w<10*cost(25)+8*cost(125)
    for p,q,J,f,C,U,V in CUTS:
        release.check(p,q,tuple(J.items()),f,C,U,V)
    print('rank 77 four fours, exponent rectangles',len(CUTS))
