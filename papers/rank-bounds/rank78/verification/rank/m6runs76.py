"""Six fours. New sparse run comparisons and isolated 5,13 test."""
from fractions import Fraction as F
from dual75 import records


def verify():
    w = F(1,64)
    def c(b):
        return w-F(1,b*b)
    V = F(1,10**8)
    h = F(8999,10**5)
    R = V+F(6,16)+68*w-1-h
    R0 = F(34752,10**5)
    assert R<R0<min(5*c(25)+21*c(121),13*c(25)+11*c(121),23*c(121))
    assert R0<13*c(169)+min(10*c(25),6*c(25)+4*c(125))+2*c(9)
    case = records((2,3,5,13),36,1,1,[0]*4,[None])
    assert not case[-1]
    R1 = F(37569,10**5)
    assert F(36006,10**5)+w<R1<min(5*c(25)+21*c(121),15*c(25)+11*c(121))
    assert R1<6*c(25)+8*c(125)+11*c(121)
    assert V+F(6,16)+F(1,5)+F(1,11)+52*w-1-F(11091,10**5)<25*c(49)
    assert V+F(6,16)+F(1,5)+F(2,11)+41*w-1-h-2*c(110)<19*c(49)
    print("Six fours and sparse runs",R,R1,"isolated 5,13 modulus",case[1],"survivors",len(case[-1]))


if __name__ == "__main__":
    verify()
