"""Cost comparisons for sparse five and eleven under six fours."""
from fractions import Fraction as F


def verify():
    def c(b):
        return F(1,64) - F(1,b*b)
    R = [F(1,10**8)+F(6,16)+F(j,7)+F(67-7*j,64)-1-F(8999,10**5)
         -2*(j-1)*c(42)-c(12) for j in (1,2)]
    assert F(1,(8*9*125*7*1331)**2) < F(1,10**8)
    assert c(6)+c(18) > 0
    assert max(R) < F(36006,10**5)
    assert min(5*c(25)+21*c(121), 14*c(25)+11*c(121),
               5*c(25)+8*c(125)+11*c(121)) > F(36006,10**5)
    print("Two sparse primes with six fours", R)


if __name__ == "__main__":
    verify()
