"""Exact cost comparisons and short CRT tests through rank 75."""
from itertools import combinations,product
from fractions import Fraction as F

w=F(1,64)
def c(b):
    return w-F(1,b*b)

def small(m):
    H=9 if m==2 else 4
    strings=[(2,), (1,1)]
    if m==3:
        strings += [(1,2), (2,1), (1,1,1)]
    for a in range(2,10):
        P=5**(2*a-1)
        T=min(P,5**7)
        for digits in strings:
            for gaps in combinations(range(1,a-1),len(digits)-1):
                C=sum(d*5**(2*i) for d,i in zip(digits,(0,*gaps)))
                for x,y,z in product(range(2,H),range(11,121),(-1,1)):
                    t=2**x*3**y
                    if (t*7*C+z)%T==0 and (t*P+z)%7==0:
                        yield m,x,y,z,a,digits,gaps

def verify():
    for q,p,j,m in ((7,13,1,1),(7,13,1,2),(7,17,2,2),(11,13,1,4)):
        R=F(1,10**8)+F(m,16)+F(1,5)+F(j,q)+(69-m-q*j)*w-1
        assert R < (2*p-1)*c(p*p) + ((q,p,j,m)==(7,13,1,2))*2*c(20)
    R=F(1,6300**2)+F(2,16)+F(1,7)+65*w-1
    assert (R-6*c(42)-2*c(6)-c(36)-c(100)-F('0.1668') < F('0.02027')
            < min(3*c(40),c(30)+c(60),2*c(10)+c(20),c(10)+c(40)))
    for m,K,A in ((0,8,'0.12369'),(1,12,'0.17057')):
        R=F(1,10**8)+F(m,16)+F(1,7)+(67-m)*w-1
        assert R-6*c(42)-2*c(6)< F(A)<(K+1)*c(25)
    for m,K,A in ((2,13,'0.18697'),(3,16,'0.23384')):
        R=F(1,10**8)+F(m,16)+F(1,7)+(67-m)*w-1
        assert R-6*c(42)-c(36)-c(500)-2*c(6) < F(A) < (K+1)*c(25)
        assert not list(small(m))
    assert F('0.18697') < min(15*c(25),10*c(25)+4*c(125),5*c(25)+8*c(125))
    H=4*c(42)+c(7*3**11)+c(875)+c(4*3**11)+c(500)
    assert R-H-2*c(6)-F('0.02256') < F('0.20938') < 15*c(25)
    pairs={(a,b,u) for a,b,u,s in product((2,3),range(12),range(1,12,2),(-1,1))
           if (26*2**a*3**b*5**u-s)%7==0 and (7*2**a*3**b*5**u-s)%13==0}
    assert pairs=={(2,2,11),(2,5,5),(2,8,11),(2,11,5)}
    print("Small multiplicities, rank 75   costs verified   CRT survivors 0")

if __name__=='__main__':
    verify()
