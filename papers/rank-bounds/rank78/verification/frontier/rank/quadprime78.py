"""Mixed five with a larger index-one packet."""
from smallten74 import c,w
from fractions import Fraction as F


def verify():
    minimum=F(1668,10000)
    paired=F(1,7700**2)+F(4,16)+F(1,7)+F(1,11)+43*w-1
    assert paired-6*c(56)-2*c(55)-c(100)-minimum<F(2278,100000)
    assert 2*c(10)+c(20)==F(24375,10**6)
    R=lambda p:F(4,16)+F(1,p)+(72-p)*w+F(1,(900*p)**2)-1-c(36)-c(100)-minimum
    for n in (4,6,9,12):
        v=R(13)-n*c(52)-2*((n-1)//2)*c(6)
        assert v<F(1491,100000)
        print(13,n,v)
    for n,charges,bounds in (
            (4,[55]*4,[3568]),
            (7,[55]+[110]*6,[1262,1262,3692]),
            (10,[110]*10,[1435]*4+[3866])):
        for x,b in enumerate(bounds):
            v=R(11)-sum(map(c,charges))-2*x*c(6)
            assert v<F(b,100000)
            print(11,n,x,v)
    L=F(3866,100000)
    assert minimum+L<min(16*c(20),9*c(20)+3*F(417,10000),F(215,1000))
    assert L<min(3*c(40),c(30)+2*c(60),4*c(20),F(417,10000))
    T=F(2136,100000)
    assert 2*c(10)+c(20)>c(10)+c(90)+c(180)-c(36)>T
    assert 3*c(9)>c(12) and T+c(10)+c(12)+c(500)-c(100)>F(3568,100000)
    assert T+c(10)+2*c(12)>L
    integers=[d for d in range(9,23) if d!=11 and (3*5*11)**3%d==0]
    triples=[]
    for a in integers:
        if a>15:continue
        for b in integers:
            if not a<=b<=10*a//(a-5):continue
            u=F(1,5)-F(1,a)-F(1,b)
            if abs(u.numerator)==1 and u.denominator>=b:
                triples.append((a,b,int(1/u)))
    assert triples==[(9,9,-45),(9,15,45),(15,15,15)]
    print("Neutral block triples",triples)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions.")
    verify()
