"""Seven isolated outside J, mixed five at rank 77."""
from smallten74 import c,w
from fractions import Fraction as F

def verify():
    R=F(4,16)+72*w+F(1,10**8)-1
    h=F(1668,10000)
    D=F(5574,100000)
    a=2*(c(6)+c(98))
    assert R<13*c(49)+h+c(36)+c(100)+c(196)
    V=R-7*c(49)-c(36)-c(100)-c(1372)
    print("Remaining allowance",V)
    assert V<h+D<min(16*c(40),20*c(20),F(26439,100000))
    assert c(98)>a>F(67,10000)
    assert min(4*c(20)+a,h/2)>D
    assert 3*c(40)+2*c(10)>D
    assert c(30)+2*c(60)+min(c(98),a+c(10))>D
    assert 2*c(20)>3*c(10)
    assert 2*c(10)+c(40)+2*c(490)>D
    T=4*c(10)+min(c(20),c(40))
    print("Neutral and dyadic lower bound",T)
    assert T==F(35625,10**6)
    J=min(c(98)+min(3*c(9),c(12)),a+2*c(12),4*c(12))
    assert D-T<F(2012,100000)<J
    print("Final excess",T+J+h-V)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions.")
    verify()
