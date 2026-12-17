"""Alternative cost test for the mixed-seven theorem at rank at most 75."""
from fractions import Fraction as F
from itertools import product


def verify():
    w=F(1,64)
    def c(n):
        return w-F(1,n*n)
    v=F(1,(8*9*385)**2)
    L=12*(c(14)+c(98))
    H=2*c(40)+4*c(56)-v
    assert 7*c(40)>H and c(6)+c(18)>0 and c(12)>2*c(9)
    R=v+F(6,16)+F(1,5)+F(1,11)+52*w-1-H-L
    A=F('0.07466')
    B=F('0.05961')
    assert R<A and A-min(c(14)+2*c(9),c(42))<B
    assert B<min(45*c(14)-L,27*c(28)-L,24*c(98)-L,9*c(28)-L/6,6*c(14))
    assert 75-1-6-16-6<48
    assert all(pow(p,60,q)==1 for p in (2,3,7) for q in (5,7,11) if p!=q)
    assert all(pow(p,2,q)==1 for p in (-1,1) for q in (5,7,11))
    for a,b,e,s in product(range(60),range(60),range(1,60,2),(-1,1)):
        T=2**a*3**b
        if (4*55*T-s)%7:continue
        assert (11*7**e*T-s)%5 or (5*7**e*T-s)%11
    print('Rank 75 mixed seven. Hit cost',H,'allowance',R,'after neutral fiber',R-min(c(14)+2*c(9),c(42)))
    print('Quadratic coefficient checks passed')


if __name__=='__main__':
    verify()
