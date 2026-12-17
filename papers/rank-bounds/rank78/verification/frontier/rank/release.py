"""Rank 76. Four fours and at least five primes, applied to late76.Profile.
The C++ patch at the end includes the five-hit test on 23571113.
"""
from fractions import Fraction as F
from functools import cache
from sparse76 import few

w=F(1,64)
def c(b):return w-F(1,b*b)
def isolated(x):
    return x.m==4 and len(x.S)>=5 and x.dense==1 and x.edges<={6} and 3 in x.S

def bound(x,p):
    assert isolated(x) and p in x.sparse
    A=F(1,10**8)+F(4,16)+sum(F(j,q) for q,j in x.J.items())+(71-sum(q*j for q,j in x.J.items()))*w-1
    A-=3*c(20)+sum(((q-1)*x.digit[x.S.index(q)]+1)*c(q*q) for q in x.sparse if q!=p)
    return min(p-1,int((A/c(p*p)-1)//(p-1)))

def exclusion(x):
    S,J,P=x.S,x.J,x.sparse
    if x.m!=4 or len(S)<5:return
    if S in ((2,3,5,7,11),(2,3,5,7,13),(2,3,5,7,17),(2,3,5,7,11,13)):
        if J.get(7)==2 and all(p in J for p in S[4:]):return 'mixtriple77'
    if S==(2,3,5,7,11) and J=={5:1,7:2} and P=={11}:return 'double71177'
    if S==(2,3,5,11,17) and J=={5:1,11:1,17:1}:return 'five1117'
    if isolated(x):
        if S==(2,3,5,7,11,17) and J=={5:1,7:2,11:1} and P=={17} and bound(x,17)==1:return 'single175711'
        if S==(2,3,5,11,13) and J=={5:1,11:1} and P=={13} and bound(x,13)==1:return 'singleshort477'

# (p,q,packet indices,minimum digit sum at p,maximum,U,V).
# q=0 denotes one sparse prime. These are sufficient rectangles,
# not asserted optimal. q is always single when present.
CUTS=(
    (5, 0, {7: 1, 11: 1}, 2, 4, 47, 33),
    (5, 0, {7: 1, 11: 2}, 1, 3, 77, 36),
    (11, 0, {5: 1, 7: 1}, 2, 2, 83, 104),
    (5, 0, {7: 1, 13: 1}, 1, 3, 58, 41),
    (5, 13, {7: 2}, 1, 3, 120, 120),
    (7, 13, {5: 1}, 1, 2, 120, 120),
    (7, 0, {5: 1, 13: 1}, 2, 3, 96, 120),
    (13, 0, {5: 1, 7: 2}, 2, 2, 120, 109),
    (7, 0, {5: 1, 17: 1}, 1, 2, 30, 120),
    (17, 0, {5: 1, 11: 1}, 1, 1, 120, 120),
    (13, 0, {7: 2, 11: 1}, 1, 1, 120, 120),
    (5, 0, {7: 2, 11: 1, 13: 1}, 1, 2, 45, 120),
    (7, 0, {5: 1, 11: 1, 13: 1}, 1, 2, 120, 120),
    (11, 13, {5: 1, 7: 1}, 1, 1, 120, 120),
    (11, 13, {5: 1, 7: 2}, 1, 1, 120, 120),
    (11, 0, {5: 1, 7: 1, 17: 1}, 1, 1, 120, 120),
    (17, 0, {5: 1, 7: 1, 11: 1}, 1, 1, 120, 120),
    (11, 0, {5: 1, 7: 2, 17: 1}, 1, 1, 120, 120),
    (17, 0, {5: 1, 7: 1, 13: 1}, 1, 1, 120, 120),
    (17, 0, {5: 1, 7: 2, 13: 1}, 1, 1, 120, 120),
)
@cache
def check(p,q,J,f,A,U,V):
    assert not list(few(p,A,f,q or None,dict(J),low=(2,2),high=(U,V)))

def split(x):
    if not isolated(x) or x.edges!={6} or x.exact:return
    a,b=x.low[:2]
    if x.S==(2,3,7,11,13) and x.J=={7:1,11:1,13:1}:
        U,V=26,25
    else:
        for p,q,J,f,A,U,V in CUTS:
            if x.J!=J or x.sparse!=({p,q} if q else {p}):continue
            if x.digit[x.S.index(p)]<f:continue
            assert bound(x,p)<=A and (not q or bound(x,q)<=1)
            check(p,q,tuple(J.items()),f,A,U,V)
            break
        else:return
    # The union of the two children covers each original job
    # separately. Retain both even if a sibling also covers the tail.
    out=[]
    terms=((max(a,U),b),(a,max(b,V))) if a<U and b<V else ((a,b),)
    single5=x.S==(2,3,5,7,13) and x.J=={7:1,13:1} and x.digit[2]==1
    for i,j in terms:
        z=list(x.row)
        z[x.start:x.start+2]=[i,j]
        out.append(tuple(z))
        if single5:
            z[x.start+len(x.S)+2]=2
            out.append(tuple(z))
    if len(out)==1 and out[0]==x.row:return
    return tuple(out)

def verify():
    for p,q,J,f,A,U,V in CUTS:
        check(p,q,tuple(J.items()),f,A,U,V)
    print('Rank 76, m=4 CRT rectangles',len(CUTS))


