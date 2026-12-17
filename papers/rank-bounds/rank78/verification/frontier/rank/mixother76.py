"""Other mixed-five and mixed-seven costs at rank 75."""
from fractions import Fraction as F

def verify():
    w=F(1,64)
    def c(b):
        return w-F(1,b*b)
    v=F(1,10**8)
    ordinary=F(8999,100000)
    L7=12*(c(14)+c(98))
    R=v+F(6,16)+F(1,5)+63*w-1-ordinary
    assert R<min(21*c(121)+24*c(14),11*c(121)+L7)
    assert R+F(1,13)-13*w-L7<F(3235,100000)
    assert 75-1-6-5-13-6<48
    print('Seven mixed',R,R+F(1,13)-13*w-L7)
    L5=F(1668,10000)
    R=v+F(6,16)+68*w-1-L5
    assert R-ordinary-11*c(121)<F(18,1000)
    R+=F(1,13)-13*w
    H=2*(c(72)+c(104)+c(200))-v
    assert H<7*c(72)
    E=R-H-min(4*(c(6)+c(78)),c(52))
    assert E-c(12)<F(3516,100000)
    assert E<min(4*c(40),c(30)+2*c(60),2*c(10)+c(40)+c(80))
    assert E-c(12)<3*c(10)+c(20)
    print('Five mixed',E,E-c(12))

if __name__=='__main__':
    verify()
