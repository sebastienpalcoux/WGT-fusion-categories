"""Mixed profiles with six fours and at most 78 labels."""
from fractions import Fraction as F
from itertools import product
from math import lcm,prod
from mixed6r77 import c,v,w,H,L5,L7,raw,initial

def crt(J,q):
    L=lcm(4,q-1 if q else 1,*(r-1 for r in J))
    for g in (range(1,L,2) if q else (0,)):
        Q=q**g
        K=5*Q*prod(J)
        for a,b in product(range(1,L+1),range(L)):
            M=K*2**a*3**b
            if (M//10)%5 not in (1,4):continue
            for s in (1,-1):
                if q and (M//Q-s)%q:continue
                if any((j*M//r-s)%r for r,j in J.items()):continue
                yield a,b,g,s

def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    R=raw({})+2*w
    assert 3*c(9)>c(12)>2*c(9)
    for q,z in ((7,13),(11,11),(13,13)):
        G=2*(c(72)+c(200)+c(8*q**3))-v
        E=R-G-L5-z*c(q*q)
        assert G<7*c(72)
        if q==11:
            assert R-G-L5<21*c(121)
            assert R-18*c(1000)<F(215,1000)
            assert R<19*c(1000)+L5+F(2256,10**5)
        else:
            assert E<F(2656,10**5)
            assert E<min(F(3516,10**5),4*c(40),c(30)+2*c(60),c(10)+c(40)+c(80),2*c(10)+c(20)+c(12))
            assert E+L5<F(215,1000)
        print('Four primes',q,'E',E)
    R=initial({5:1},2)+2*w
    assert R<min(21*c(121)+24*c(14),13*c(169)+L7)
    E=R-11*c(121)-L7
    assert E<min(F(195,10000),24*c(28)-L7,5*c(14),2*c(56))
    for J in ({5:1,17:1},{5:1,11:1,13:1}):
        R=initial(J,len(J))+2*w
        assert R<min(F(29634,10**5),L7,48*c(14),33*w-F(6,49),28*c(14)+2*c(9))
        print('Mixed seven',J,R)
    for j in (1,2):
        for q,J in ((0,{7:j,11:1,13:1}),(11,{7:j,13:1}),(13,{7:j,11:1}),(0,{7:j,11:1,17:1})):
            R=initial(J,4-j)+2*w
            if J=={7:2,11:1,13:1}:R-=c(52)-c(20)
            if q:
                assert R<(2*q-1)*c(q*q)+16*c(10)
                R-=q*c(q*q)
            assert R<F(20882,10**5) and R<F(215,1000)
            if q or 17 in J:assert R<L5
            else:
                assert 78-1-6-sum(r*i for r,i in J.items())-6-2<=32
            assert R<28*w-F(4,25)
            assert not list(crt(J,q)),(J,q)
            print('Mixed five, three additional primes',J,q,R)
    assert initial({11:1,13:1},2)+2*w<F(175,1000)
    assert initial({13:1},2)+2*w-7*c(49)<L5
    assert initial({11:1},2)+2*w-7*c(49)<F(194,1000)
    assert initial({11:1},2)+2*w<13*c(49)+min(32*c(10),28*w-F(4,25),17*c(10)+c(12))
    E=F(20882,10**5)-L5
    assert E<min(4*c(40),c(30)+2*c(60))
    assert E-c(12)<min(F(3516,10**5),4*c(10)+c(20),c(10)+c(40)+c(80))
    print('Mixed checks passed.')
if __name__=='__main__':verify()
