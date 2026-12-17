"""Rank 78, four fours and dense isolated five with one seven-packet."""
from fractions import Fraction as F


def applies(x):
    return (x.m==4 and x.S==(2,3,5,7) and x.J=={7:1}
            and x.edges=={6} and x.dense==5 and min(x.low[1:3])>=2)


def verify():
    if not __debug__: raise RuntimeError('Enable assertions')
    w=F(1,64)
    def c(b): return w-F(1,b*b)
    def R(x):
        return (F(4,16)+F(1,7)+66*w+F(1,6300**2)-1
                -(3-x)*c(42)-c(56)-c(189)-c(350)
                -x*c(630)-c(36)-c(100)-2*x*c(6))
    cap=max(R(0),R(1)-2*c(12))
    assert cap<F(30842,100000)<min(22*c(25),20*c(125))
    assert R(0)-20*c(25)<F(2154,100000)<min(7*c(9),4*c(12))
    print('R0 R1 adjusted and final',R(0),R(1),cap,R(0)-20*c(25))
    print('active distributions',[(a,b) for a in range(6) for b in range(3) if 4*a+10*b==20])


if __name__=='__main__': verify()
