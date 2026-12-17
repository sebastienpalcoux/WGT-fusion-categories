"""Only rank at most 74 in the two mixed-seven profiles."""
from fractions import Fraction as F
from itertools import product


def verify():
    w=F(1,64)
    def c(n):
        return w-F(1,n*n)
    v=F(1,(8*9*385)**2)
    L=12*(c(14)+c(98))
    assert 6*c(40)-v>F('0.08999') and c(6)+c(18)>0
    R=v+F(6,16)+F(1,5)+F(1,11)+51*w-1-F('0.08999')-L
    A=F('0.06027')
    B=F('0.04975')
    assert R<A<45*c(14)-L and A-c(14)<B
    assert B<min(27*c(28)-L,24*c(98)-L,9*c(28)-L/6,6*c(14))
    assert 74-1-6-16-6<48
    assert all(pow(p,60,q)==1 for p in (2,3,7) for q in (5,7,11) if p!=q)
    assert all(pow(p,2,q)==1 for p in (-1,1) for q in (5,7,11))
    for a,b,e,s in product(range(60),range(60),range(1,60,2),(-1,1)):
        T=2**a*3**b
        if (4*55*T-s)%7:continue
        assert (11*7**e*T-s)%5 or (5*7**e*T-s)%11
    print('Rank 74 mixed seven. Allowance above base cost', R, 'after neutral fiber',R-c(14))
    print('Quadratic coefficient checks passed')


if __name__=='__main__':
    verify()
