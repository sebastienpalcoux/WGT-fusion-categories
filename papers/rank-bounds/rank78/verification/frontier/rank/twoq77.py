"""A small mixed case and a single active set at seventeen."""
from fractions import Fraction as F
from singleshort75 import initial,lift

def verify():
    w = F(1,64)
    c = lambda b: w-F(1,b*b)
    for j in (1,2):
        R = F(1,10**8)+F(3,16)+F(j,7)+F(1,13)+(59-7*j)*w-1
        for x in range(3):
            D = (1+int(x>0))*c(12)
            if j==1 and x<=1:
                assert R-17*c(10)-9*c(40)-2*x*c(6)-D < -F('0.0039')
            N = max(4,2*x+2) if j==1 else max(5,2*x+4)
            assert R-N*c(42)-2*x*c(6)-D-F('0.1668') < F('0.0031')
    assert c(42)+c(6)>0
    assert F('0.0031')+2*c(12)<2*c(10)+c(20)
    assert F(1,10**8)+F(2,16)+F(1,5)+F(1,7)+61*w-1<33*c(17**2)
    R = initial(17,1,48)
    assert len(R)==15640 and not lift(17,48,240,R)
    print('Mixed 5 at 7,13 costs checked. Sparse 17 at 5,7. Records 15640,0.')

if __name__=='__main__':
    verify()
