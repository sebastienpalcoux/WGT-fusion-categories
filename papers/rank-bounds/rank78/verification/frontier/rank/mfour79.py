"""Four fours, at least five prime factors, no edges other than 6."""
from fractions import Fraction as F
from math import prod
from functools import cache
import release, double479, signed479
from project78 import project
from means78 import exclusion as means
from powers78 import cases as old_cases
from large479 import cases as added_cases
large_cases=old_cases+added_cases

w=F(1,64)
def cost(b):
    return w-F(1,b*b)

def covers(x):
    return x.m==4 and len(x.S)>=5 and x.edges<={6}

def allowance(x):
    """After vacuum, fours, complete packets, three small hits, high exponents."""
    a,b=x.low[:2]
    bonus=w-F(2,729**2) if (a>=17 or b>=11) else F()
    if x.edges=={6}:
        bonus=max(bonus,2*cost(12))
    if x.dense==1 and (x.J=={5:1,7:2} and x.sparse=={11,13} or
                       x.J=={5:1} and x.sparse=={7,17}):
        # The preliminary digit limits (2,1) already force this range.
        bonus=max(bonus,w-F(2,729**2))
    return (F(1,10**8)+F(4,16)+sum(F(j,q) for q,j in x.J.items())
            +(73-sum(q*j for q,j in x.J.items()))*w-1-3*cost(20)-bonus)

def powercap(x,p):
    assert p in x.sparse and 3 in x.S
    budget=allowance(x)-sum(((q-1)*x.digit[x.S.index(q)]+1)*cost(q*q)
                             for q in x.sparse if q!=p)
    return int(budget//cost(p*p))

def bound(x,p):
    clips=min(p-1,(powercap(x,p)-1)//(p-1))
    rest=allowance(x)-sum(((q-1)*x.digit[x.S.index(q)]+1)*cost(q*q) for q in x.sparse if q!=p)
    if powercap(x,p)<=p*p-3:
        clips=min(clips,1+int((rest-p*cost(p*p))//((p-1)*cost(p**3))))
    return clips

def exclusion(x):
    if not covers(x) or 3 not in x.S:return
    J,S,P=x.J,x.S,x.sparse
    if len(S)==5 and J in ({5:1,11:1,13:2},{5:1,11:1,19:1},{5:1,13:1,17:1}):
        return 'threeq78'
    if S==(2,3,7,11,13) and J=={7:1,11:1,13:1}:return 'sign7q78'
    if S in ((2,3,5,7,11),(2,3,5,7,11,13)) and J.get(5)==1 and J.get(7)==2 and P=={11} and all(J.get(q)==1 for q in S[5:]):
        return 'h7q78'
    if S==(2,3,5,7,11,17) and J=={5:1,7:2,11:1,17:1}:return 'h7q78'
    if S in ((2,3,5,7,11),(2,3,5,7,13),(2,3,5,7,17),(2,3,5,7,11,13)):
        if J.get(7)==2 and all(p in J for p in S[4:]):return 'mixtriple77'
    if S==(2,3,5,11,17) and J=={5:1,11:1,17:1}:return 'five1117'
    if S==(2,3,5,7,13) and J=={5:1,7:2} and P=={13}:return 'double71377'
    if x.dense!=1:return
    if any(x.digit[S.index(p)]>bound(x,p) for p in P):return 'digit479'
    if S==(2,3,5,7,11,17) and J=={5:1,7:2,11:1} and P=={17} and bound(x,17)==1:
        return 'single479'
    if S==(2,3,5,11,13) and J=={5:1,11:1} and P=={13} and bound(x,13)==1:
        return 'single479'
    if S==(2,3,5,7,13,17) and J=={5:1,7:2,13:1} and P=={17} and bound(x,17)==1:
        return 'power478'
    if x.exact:return means(x)
    if len(P)==1 and (x.J in ({7:1,11:1},{7:1,11:2},{7:1,13:1}) and P=={5}
                  or x.J=={5:1,7:1} and P=={11}):
        p,=P
        q,=(J.keys()-{7})
        if bound(x,p)<=(3 if q==13 else 4):
            # Projections here are complete without the older exact means filter.
            N=next(n for t,L,n in large_cases if t==p and L==prod(x.J))
            terms=((p,x.digit[x.S.index(p)],bound(x,p),N),)
            for row in project_rows(x,terms,False):
                y=type(x)(row)
                assert y.low[0]>=6
                assert prod(t**e for t,e in zip(y.S,y.low))>=signed479.threshold(q,J[q],p)
            return 'signedproject479'

CUTS=(
    (5,11,{7:2},2,3,120,120),
    (5,13,{7:1},1,2,120,120),
    (13,0,{5:1,7:1},2,2,120,120),
    (7,17,{5:1},1,1,120,120),
)+release.CUTS

def rectangle(x):
    # The two single digits in the 7,13 pair are also used when 3 is isolated.
    
    for p,q,J,f,C,U,V in CUTS:
        if x.J!=J or x.sparse!=({p,q} if q else {p}):continue
        if x.digit[x.S.index(p)]<f:continue
        if bound(x,p)>C or (q and bound(x,q)>1):continue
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

def project_rows(x,P,omit_means=True):
    """P records (prime,lower digit sum,upper digit sum,excluded valuation)."""
    U,V=40,26
    assert x.sparse=={p for p,*_ in P}
    a,b=x.low[:2]
    yield raise_lows(x,{2:U,3:V})
    for a1,b1,*es in project(tuple(x.J.items()),P,U,V):
        if a1<a or b1<b or any(e<x.low[x.S.index(p)] for (p,*_),e in zip(P,es)):continue
        t=raise_lows(x,{2:a1,3:b1,**{z[0]:e for z,e in zip(P,es)}},True)
        if not omit_means or not means(type(x)(t)):yield t

def refine(x):
    if x.exact or not x.J:return (x.row,)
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
        assert all(bound(x,p)<=1 or
                   (x.J=={5:1} and p==7 and x.digit[3]==1) for p in P)
        return (raise_lows(x,{2:60,3:38}),
                raise_lows(x,{p:{7:21,11:17,13:15}[p] for p in P}))
    for J,p,q,C in double479.cases:
        if x.J!=J or P!={p,q}:continue
        if bound(x,p)>C or bound(x,q)>1:continue
        return (raise_lows(x,{2:double479.U,3:double479.V}),
                raise_lows(x,{r:double479.barrier(r,double479.T) for r in P}))
    return (x.row,)

def split(x):
    if not covers(x) or 3 not in x.S or x.dense!=1 or x.exact:return
    out=tuple(dict.fromkeys(t for row in rounded(x) for t in refine(type(x)(row))))
    assert out
    if out!=(x.row,):return out

def verify():
    assert 2*(cost(729)+cost(6))+cost(12)==w-F(2,729**2)
    assert 2*cost(729)>w-F(2,729**2) and cost(2**16)>w-F(2,729**2)
    assert cost(6)+3*cost(18)>2*cost(12)
    for p,q,J in ((7,17,{5:1}),(11,13,{5:1,7:2})):
        A=F(1,10**8)+F(4,16)+sum(F(j,t) for t,j in J.items())
        A+=(73-sum(t*j for t,j in J.items()))*w-1-3*cost(20)
        assert A<(3*p-2)*cost(p*p)+q*cost(q*q)
        assert A<p*cost(p*p)+(2*q-1)*cost(q*q)
        release.check(p,q,tuple(J.items()),1,2,17,11)
        A-=w-F(2,729**2)
        assert A<(2*p-1)*cost(p*p)+q*cost(q*q)
    assert 96*F(300000000,5)**4<min(2**112,3**112)
    assert 6*F(300000000,7)**2<min(2**55,3**37)
    for p,q,J,f,C,U,V in CUTS:
        release.check(p,q,tuple(J.items()),f,C,U,V)
    print('rank 78 four fours, exponent rectangles',len(CUTS))

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    verify()
