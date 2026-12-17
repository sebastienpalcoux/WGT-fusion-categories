"""Six fours with a seven-packet through rank seventy-five."""
from fractions import Fraction as F


def verify():
    w = F(1,64)
    def c(b):
        return w-F(1,b*b)
    L = F(4630,10**5)
    assert L < min(5*c(42)+2*c(6),c(42)+2*c(1701))
    R = F(6,16)+F(1,7)+F(1,10000)+54*w-1-L
    bound = F(31541,10**5)
    assert R < bound < min(24*c(30),36*c(15),20*c(125)+min(c(12),2*c(27)))
    assert c(30)>c(10)+c(12)
    e=c(6)+c(54)
    mixed = F(292,1000)+c(10)+min(2*c(27),c(12)+min(2*c(27),c(27)+2*e,4*e))
    both = F(293,1000)+c(10)+min(2*c(15),c(12)+2*min(c(15),2*(c(6)+c(30))))
    assert min(mixed,both)>bound
    print("Seven-packet with six fours", R, mixed, both)


if __name__ == "__main__":
    verify()
