"""Rank 75 mixed-five allowances with six fours."""
from fractions import Fraction as F
from itertools import product

def verify():
    w=F(1,64)
    def c(b):
        return w-F(1,b*b)
    v=F(1,10**8)
    ordinary=F(8999,100000)
    improved=2*(c(56)+c(72)+c(200))-v
    assert improved<7*c(56)
    floor=F(1668,10000)
    tiny=F(3516,100000)
    for q,j in product((11,13,17),(1,2)):
        R=v+F(6,16)+F(j,7)+(68-7*j)*w-1-2*(j-1)*c(42)
        assert R-ordinary < (2*q-1)*c(q*q)+16*c(10)
        assert R-ordinary-q*c(q*q)<F(215,1000)
        extra=R-improved-q*c(q*q)-floor
        if q==11:
            assert extra-c(12)<tiny
        else:
            assert extra<F(18,1000)
        print('Sparse',q,'index',j,'allowance above five-active floor',extra)
    assert 3*c(9)>c(12)
    assert min(4*c(40), c(30)+2*c(60), c(10)+c(40)+c(80)+3*c(10))>tiny+c(12)
    assert 4*c(10)+c(20)>tiny
    assert 2*c(10)+c(20)>F(18,1000)
    for j in (1,2):
        R=v+F(6,16)+F(j,7)+F(1,11)+F(1,13)+(44-7*j)*w-1-2*(j-1)*c(42)
        L=R-ordinary
        assert L<min(F(18,100),22*w-F(4,25),floor+F(18,1000))
        assert 75-7-7*j-11-13-6<32
        assert F(4,25)>F(13,100)+F(8,400)
        found=[]
        for a,b,s in product(range(3,63), range(2,62), (-1,1)):
            M=2**a*3**b*5*7*11*13
            if all((M//p*h-s)%p==0 for p,h in ((7,j),(11,1),(13,1))):
                found.append((a,b,s))
                assert M//10%5 not in (1,4)
        print('Three packets index',j,'five-active allowance',L,'congruences',len(found))

if __name__=='__main__':
    verify()
