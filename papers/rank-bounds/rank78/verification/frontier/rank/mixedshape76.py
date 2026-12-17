"""Mixed five, six fours and two packets. Run with the archived pair13.py."""
from itertools import product
from fractions import Fraction as F
from pair13 import eight

def verify():
    pairs={(y%16,x%16) for y,x in eight()}
    assert pairs=={(13,13),(3,7),(1,7),(7,3),(1,1)}
    for x in {x for y,x in pairs}:
        ys=[y for y,t in pairs if t==x]
        for Y in product(ys,repeat=3):
            assert (4-3*sum(Y)-x)%16
    print("Even pair test", sorted(pairs), "survivors",0)
    w=F(1,64)
    def c(b):
        return w-F(1,b*b)
    R=F(1,10**8)+F(6,16)+F(1,7)+F(1,13)+48*w-1
    assert R-7*c(56)<F(25055,10**5)
    assert R-7*c(56)-F(3865,10**5)<F(199,1000)
    R-=7*c(112)+F(1668,10**4)
    assert R<F(69164,10**6)
    H=(c(91)+2*c(52),c(91)+c(21)+2*(c(6)+c(42)),c(91)+2*(c(6)+c(42))+2*(c(6)+c(78)))
    B=min(2*c(10)+4*c(40),c(30)+2*c(60),2*c(10)+c(20)+2*c(12),2*c(10)+c(40)+c(80))
    margins=(H[0]+2*c(10)+c(20)-R,H[1]+B-R,H[2]+B-R)
    assert min(margins)>F(48,10**5)
    print("Exact cost margins", *margins)

if __name__=="__main__":
    verify()
