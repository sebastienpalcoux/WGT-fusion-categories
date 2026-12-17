"""Six fours, mixed five, sparse q. Exact checks through rank 78."""
from fractions import Fraction as F
from mixed6r77 import c, v, w, H, raw, L5 as L


def applies(x):
    return (x.m==6 and x.S[:4]==(2,3,5,7) and len(x.S)==5
        and x.S[4] in (11,13,17,19) and x.sparse=={x.S[4]}
        and x.J in ({7:1},{7:2}) and x.low[1]>=2
        and 10 in x.edges and x.edges<={6,10,15})


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    A=2*(c(40)+c(56)+c(72))-v
    G=2*(c(56)+c(72)+c(200))-v
    assert H<A<7*c(40) and A<G<7*c(56)
    assert c(30)>c(10)+c(12)>F(131,10000)
    assert 3*c(9)>c(12)
    for j in (1,2):
        T=raw({7:j})+2*w-2*(j-1)*c(42)
        for q in (11,13,17,19):
            assert 70<q*q
            assert T-A-(2*q-1)*c(q*q)-16*c(10)<F(131,10000)
            assert 16*c(10)+F(131,10000)<L
            b=T-G-q*c(q*q)
            assert b<F(26439,10**5)
            if q>=17:assert b<L
            if q==13:assert b-L<F(591,10000)
            if q==13:assert b-L-2*(j-1)*(c(200)-c(42))<F(58,1000)<4*c(10)+2*c(20)+3*c(9)
    P=2*(c(6)+c(726))
    E=raw({7:1})+2*w-G-11*c(121)-c(42)-L
    for z in (42,200):
        Y=raw({7:2})+2*w-G-11*c(121)-2*c(z)-L
        X=Y+G-7*c(56)-c(121)
        U=Y-2*c(121)
        Z=Y-P
        print('q=11, seven bound',z,'E X U Z',E,X,U,Z)
        D3=2*c(12)+4*(c(6)+c(18))
        assert D3<4*c(12)
        assert L+max(E,X,U,Z-c(12))<F(242,1000)
        assert L+max(E-c(12),X,U,Z-D3)<18*c(20)
    a=F(242,1000)
    assert a<min(16*c(50),9*c(20)+3*L/4,3*L/2,L+6*c(20),L+4*c(25)+2*c(10)+c(20))
    assert a+c(12)<L+4*c(25)+min(4*c(40),c(30)+2*c(60))
    A0=F(591,10000)
    A1=F(654,10000)
    A2=F(585,10000)
    AZ=F(826,10000)
    assert max(E+G-7*c(56),X,E-2*(c(6)+c(126)))<A1
    assert max(U,E-c(42))<A2
    assert Z<AZ
    assert 3*3*(9-2)<2*7**2 and 9*(9-3)<9*7**2
    assert 9*36*(6*w-G+2*F(1,200**2))<1
    assert F(36,7)>5
    assert 6*c(9)>2*c(12)
    D=2*c(10)+c(20)
    assert AZ<min(6*c(40),5*c(40)+2*c(10),4*c(40)+4*c(10)+c(12))
    T=c(30)+2*c(60)
    assert AZ<T+min(3*c(12)+c(20),2*c(18)+c(30))
    assert A1<T+min(3*c(12),2*c(18))
    assert A2<T+min(2*c(12),c(30))
    assert E-c(42)<F(5715,100000)<T+c(18)
    assert F(1,18)-F(1,30)>2*F(1,121)
    B=c(10)+c(40)+c(80)
    assert B+3*c(10)>2*D and c(30)>2*c(10)
    assert min(2*c(20),3*c(30))>3*c(10)+c(12)
    assert A2<B+c(10)+2*c(12)
    assert max(A0,A1,A2)<2*D+2*c(12)
    assert AZ<2*D+4*c(12)
    assert c(6)+3*c(18)+2*c(12)>4*c(12)
    assert 78-(1+6+14+6+2+11+16)==22
    assert 2*8+2+5>22
    print('All mixed-five comparisons at rank 78 passed.')


if __name__=='__main__':verify()
