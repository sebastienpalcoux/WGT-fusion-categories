"""Mixed five, six fours, actual rank 77. Exact comparisons."""
from fractions import Fraction as F
from itertools import product
from math import prod
from mixed6r77 import c,v,w,H,initial,raw,L5 as L
from mixhub76 import resolve


def applies(x):
    if (x.m!=6 or x.S[:3]!=(2,3,5) or x.low[1]<2 or x.dense!=1 or
        10 not in x.edges or not x.edges<={6,10,15}):return False
    J,P=x.J,x.sparse
    if set(x.S[3:])!=set(J)|P:return False
    if J=={11:1,13:1} and not P:return True
    if (J=={11:1} or J=={13:1}) and P=={7}:return True
    if J.get(7) in (1,2):
        a={p:k for p,k in J.items() if p!=7}
        return ((a=={11:1,13:1} and not P) or
                (a=={11:1} and P=={13}) or
                (not a and P in ({11},{13},{17})))
    return False


def first_rows():
    assert initial({11:1,13:1},2)+w<F(159,1000)<L
    for p in (11,13):
        R=initial({p:1},2)+w
        assert R-7*c(49)<F(179,1000)
        assert R-13*c(49)<16*c(10)
    for j in (1,2):
        assert initial({7:j,11:1,13:1},4-j)+w<F(196,1000)
        R=initial({7:j,11:1},4-j)+w
        assert R-13*c(169)<F(119,1000)<L
        assert R-25*c(169)<16*c(10)
    assert F(196,1000)<min(28*w-F(4,25),F(215,1000))
    assert F(196,1000)-L<min(F(3516,10**5),4*c(40),c(30)+2*c(60),
                               c(10)+c(40)+c(80),2*c(10)+c(20)+c(12))
    assert 3*c(9)>c(12)
    assert 7**3>2*65
    triples,rows,A,E,_=resolve({13:1},5,343,36)
    assert (len(A),len(E))==(496,24018)
    assert not triples and not rows
    for j in (1,2):
        for sparse in (False,True):
            for a,b,h,t in product(range(1,61),range(60),range(1,20,2) if sparse else (1,),(-1,1)):
                Q=2**a*3**b*5*7*11
                M=Q*13**h
                if (M//10)%5 not in (1,4):continue
                if (j*M//7-t)%7 or (M//11-t)%11 or (Q-t)%13:continue
                raise AssertionError((a,b,h,t))
            print('First power CRT',j,sparse,'no solutions')


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    first_rows()
    G=2*(c(56)+c(72)+c(200))-v
    assert G<7*c(56)
    for j in (1,2):
        T=raw({7:j})+w-2*(j-1)*c(42)
        for q in (11,13,17):
            assert 70<q*q
            assert T-H<(2*q-1)*c(q*q)+16*c(10)
            assert T-H-q*c(q*q)<F(245,1000)
        assert T-H-17*c(289)<L
        B=T-G-13*c(169)-L
        assert B<F(4346,10**5)
        assert B<min(4*c(40),c(30)+2*c(60))
        assert B-c(12)<min(F(3516,10**5),c(10)+c(40)+c(80),4*c(10)+c(20))
    E=raw({7:1})+w-G-11*c(121)-c(42)-L
    P=2*(c(6)+c(726))
    assert 121-13>77
    for z in (42,200):
        Y=raw({7:2})+w-G-11*c(121)-2*c(z)-L
        X=Y+G-7*c(56)-c(121)
        U=Y-2*c(121)
        Z=Y-P
        print('Sparse eleven, moving bound',z,'E X U Z',E,X,U,Z)
        assert E<F(5658,10**5)
        assert L+max(E,Y)<F(242,1000)
        assert L+max(E,X,U,Z)<18*c(20)
    assert F(242,1000)<min(16*c(50),9*c(20)+3*L/4,3*L/2,L+6*c(20),L+4*c(25)+2*c(10)+c(20))
    M0=8*9*125*7*11**3
    assert M0>200*600
    assert 9*200**4<294*M0
    assert max(X,U)<F(44,1000)<c(30)+2*c(60)
    assert Z<F(67,1000)
    D3=2*c(12)+4*(c(6)+c(18))
    assert D3<4*c(12)
    assert max(E-c(12),X-c(12),U-c(12),Z-D3)<4*c(10)+2*c(20)
    assert 4*c(40)+2*c(10)>F(67,1000)
    assert c(30)+2*c(60)+min(4*c(12),2*c(10)+c(18))>F(67,1000)
    assert c(30)+2*c(60)+min(3*c(12),c(10)+c(18))>E
    assert F(1,30)+F(1,42)<F(1,10)
    assert c(30)>2*c(10)
    assert 4*c(10)+c(40)+c(80)>4*c(10)+2*c(20)
    assert c(10)+c(40)+c(80)>U-c(12)
    assert F(1,M0)+F(21,280)<F(1,10)
    assert F(1,M0)+F(7,280)+F(2,40)<F(1,10)
    assert F(1,M0)+F(3,280)+F(2,40)+F(2,60)<F(1,10)
    print('All mixed-five, six-four comparisons passed.')


if __name__=='__main__':verify()
