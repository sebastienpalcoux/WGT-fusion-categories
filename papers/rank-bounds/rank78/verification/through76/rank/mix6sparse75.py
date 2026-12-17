"""Exact cost comparisons in the six-fours mixed-five sparse-seven argument."""
from fractions import Fraction as F

def verify():
    w = F(1, 64)
    def c(b):
        return w - F(1, b*b)
    vacuum = F(1, 10**8)
    assert F(1, (8*9*5*343*11)**2) < vacuum
    assert c(6)+c(18) > 0
    R = vacuum + F(6,16) + F(1,11) + 56*w - 1 - 7*c(49)
    assert R < F(23445, 100000)
    G = 4*min(4*c(20), 2*c(10)+2*c(50))
    assert G == F(1668,10000)
    assert R - 6*c(40) + vacuum < min(G, 22*w-F(4,25))
    D = R - 20*c(10) - 7*c(40) + vacuum
    assert D < F(1696,100000) < min(4*c(40), c(10)+c(20),4*c(10))
    return R, D

if __name__ == "__main__":
    print("Six fours with mixed five and sparse seven", *verify())
