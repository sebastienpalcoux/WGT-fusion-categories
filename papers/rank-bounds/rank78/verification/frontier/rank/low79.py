"""Single sparse prime projections and costs through actual rank 78."""
from fractions import Fraction as F
from math import prod
from project78 import project
from mfour78 import raise_lows
import powers78

extra=((7,55,9),(13,55,7),(11,455,7))
w=F(1,64)
def c(b):return w-F(1,b*b)
def R(m,J):
    return (F(1,10**8)+F(m,16)+sum(F(j,p)for p,j in J.items())
                   +(77-m-sum(p*j for p,j in J.items()))*w-1)

def projection(x):
    if (x.m>2 or x.exact or not x.edges<={6} or x.dense!=1 or len(x.sparse)!=1
        or x.S[:3]!=(2,3,5) or len(x.S)<5 or min(x.low[:2])<2
        or not x.J or max(x.J.values())>2):return
    p,=x.sparse
    K=prod(x.J)
    if p*K not in (385,455,715,5005):return
    for q,k,n in powers78.cases+extra:
        if q!=p or k!=K:continue
        if not any(j==1 and z<=7 for z,j in x.J.items()):return
        A=0
        r=R(x.m,x.J)
        while ((A+1)*(p-1)+1)*c(p*p)<=r:A+=1
        if A>4 or r>=(p*p-2)*c(p*p):return
        f=x.digit[x.S.index(p)]
        if f>A:return ()
        U,V=40,26
        out=[raise_lows(x,{2:U,3:V})]
        for a,b,g in project(tuple(x.J.items()),((p,f,A,n),),U,V):
            if a<x.low[0] or b<x.low[1] or g<x.low[x.S.index(p)]:continue
            out.append(raise_lows(x,{2:a,3:b,p:g},True))
        return tuple(out)

def verify():
    for p,k,n in extra:
        assert not powers78.small(p,k,n)
        m=powers78.large(p,k)
        assert m>2**79
        print('Exponent extension',p,k,n,m)
    assert R(2,{5:1,7:2})<33*c(289)
    assert R(2,{5:1,7:2,11:1})<25*c(169)+3*c(20)
    assert R(2,{5:1,7:1,13:1})<21*c(121)
    assert R(2,{5:1,7:1,11:1})<25*c(169)
    assert R(0,{5:1,7:1})<25*c(169)
    print('Five allowance tests passed')

if __name__=='__main__':verify()
