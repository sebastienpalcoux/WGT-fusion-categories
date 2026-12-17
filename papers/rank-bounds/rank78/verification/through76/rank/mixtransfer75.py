"""Rational bounds in the argument with the transferred dyadic vector."""
from fractions import Fraction as F
from itertools import product

w = F(1,64)


def c(b):
    return w-F(1,b*b)


def reserve(Q,j,x):
    R = F(1,10**8)+F(4,16)+F(j,7)+F(1,Q)+(69-7*j-Q)*w-1
    if Q==11:
        N = ([4,5,7],[6,7,9])[j-1][x] if x<=2 else 2*x+j+2
    else:
        N = max(4,2*x+2*j)
    C = N*c(42)+2*x*c(6)
    if Q==11 and j==2:
        C += 2*x*(c(66)-c(42))
        if x==3:
            C += 4*(c(77)-c(42))
    D = (1+(x>0))*c(12)
    return R,C,D


def verify():
    for Q,j,x in product((11,13),(1,2),range(5)):
        R,C,D = reserve(Q,j,x)
        assert R-C-F("0.1668") < F("0.0677")
        assert R-C-D-F("0.1668") < F("0.04869")
        if Q==11:
            for s in range(2*x,2*x+5):
                n = max((s+3)//4,8-2*(s-2*x))
                assert F("0.215")+C+(s-2*x)*(c(6)+c(18))+n*c(12)>R
        elif j==2:
            assert R-C-F("0.1668")<3*w
        if j==1 and x<=(1 if Q==11 else 2):
            H = 17*c(10)+3*c(40)+6*c(42)+c(10*Q)-c(42)
            H += (Q==11)*c(55)+2*x*c(6)+D
            assert R-H < (F("0.04084") if Q==11 else F("0.03518"))
            assert R-H-3*c(10) < F("0.024")

    assert min(40*c(10),F("0.1668")+10*c(10),18*c(20),16*c(50),
               9*c(20)+3*F("0.0417"),6*F("0.0417"),
               F("0.1668")+4*c(20))>F("0.219")
    assert min(4*c(40)+2*c(10),c(30)+2*c(60)+2*c(10)+c(20),
               c(30)+2*c(60)+2*c(20),
               2*c(30)+2*c(60)-2*c(6))>F("0.0677")
    assert min(4*c(10)+2*c(20),4*c(10)+c(40)+c(80),
               2*c(10)+c(40)+c(80)-2*c(6)-c(12))>F("0.04869")
    assert min(2*c(10)+c(20),4*c(40)-2*c(12),5*c(10))>F("0.024")
    print("Dyadic transfer costs   all rational inequalities verified")


if __name__=="__main__":
    verify()
