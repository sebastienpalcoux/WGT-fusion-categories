"""Single-neighbor and two-neighbor mixed profiles at actual rank 76."""
from fractions import Fraction as F
from math import prod
from mixhub76 import resolve

w=F(1,64)
v=F(1,10**8)
L5=F(1668,10000)
limit=F(3516,100000)
H=F(8999,10**5)
def c(b):return w-F(1,b*b)
L7=12*(c(14)+c(98))
def raw(J):
    return v+F(6,16)+sum(F(j,p) for p,j in J.items())+(69-sum(p*j for p,j in J.items()))*w-1

def initial(J,n):
    f=2*c(42) if J.get(7)==2 else 2*c(110) if J.get(11)==2 else 0
    return raw(J)-f-min(H+max(0,n-1)*c(20),7*c(40)+max(int(n>0),n-2)*c(20))

def mixed7():
    assert 76-1-6-5-11-6<48
    assert initial({5:1},2)<min(21*c(121)+24*c(14),11*c(121)+L7)
    assert initial({5:1,11:2},1)<L7
    triples,rows,A,E,L=resolve({5:1,11:2},7,1,60)
    assert triples=={(-891,-55,945)}
    assert rows=={((-231,-616),(55,-330),(945,560)),((-55,-1540),(945,-540),(2079,594))}
    for row in rows:
        assert sum(x>0 for x,y in row)==2
        for x,y in row:
            assert {s for a,b,c,s in A[x%L]}=={1 if x>0 else -1}
    assert (3*891+1)%191==0 and (1-3*945)%8
    for q in (11,13):
        G=2*(c(40)+c(72)+c(8*q))-v
        R=raw({5:1,q:1})-G-c(20)-L7
        assert G<7*c(40)
        if q==13:
            assert R<F(3235,100000)
            continue
        assert R<F(7653,100000)
        assert R-min(c(14)+2*c(9),c(42))<F(6147,100000)
        assert F(6147,100000)<min(45*c(14)-L7,27*c(28)-L7,9*c(28)-L7/6,6*c(14))
        assert R<24*c(98)-L7+min(2*c(14),c(14)+2*c(9))
        print('Mixed seven with ordinary packets 5,11',R)

def mixed5():
    for J in ({7:1,19:1},{7:2,19:1},{11:1,13:1}):
        assert raw(J)-H-(2*c(42) if J.get(7)==2 else 0)<L5
    assert initial({11:1},2)-7*c(49)<L5
    assert raw({11:1})-H-13*c(49)<16*c(10)
    assert initial({7:1,11:1},3)-13*c(169)<16*c(10)
    for j in (1,2):
        R=initial({7:j,11:1,13:1},4-j)
        assert R<min(F(18,100),22*w-F(4,25),L5+F(18,1000))
        print('Mixed five with three ordinary or doubled packets',j,R)
        for q in (11,13,17):
            T=raw({7:j})-2*(j-1)*c(42)-H
            assert T<(2*q-1)*c(q*q)+16*c(10)
            R=T-q*c(q*q)
            if q==17:
                assert R<L5
            if q==13:
                G=2*(c(56)+c(72)+c(200))-v
                assert G<7*c(56)
                E=R+H-G-L5
                assert E<min(limit,4*c(40),c(30)+2*c(60),c(10)+c(40)+c(80))
                assert E-c(12)<2*c(10)+c(20)
        assert 3*c(9)>c(12)
    G=2*(c(56)+c(72)+c(200))-v
    E=raw({7:1})-G-11*c(121)-c(42)-L5
    X=raw({7:2})-7*c(56)-11*c(121)-c(121)-2*c(42)-L5
    Y=raw({7:2})-G-11*c(121)-2*c(42)-L5
    pair=2*(c(6)+c(726))
    assert Y-pair-c(12)+L5<F(215,1000)
    assert max(E,X,Y-2*c(121))+L5<F(215,1000)
    assert max(E-c(12),X-c(12),Y-2*c(121),Y-pair-2*c(12))<limit
    assert limit<4*c(10)+c(20)
    assert max(E,X,Y-2*c(121),Y-pair)<min(4*c(40),c(30)+2*c(60)+c(12),4*c(10)+c(40)+c(80))
    assert Y-2*c(121)<min(3*c(10)+c(20),c(10)+c(40)+c(80))
    assert E<min(c(30)+2*c(60),4*c(10)+c(40)+c(80))
    assert X<min(c(30)+2*c(60),4*c(10)+c(40)+c(80))
    assert E<F(41,1000) and X<F(30,1000)
    assert max(E,X)<2*c(10)+c(40)+c(80)
    print('Mixed five beside sparse eleven' ,E,X,Y,Y-pair-2*c(12))

def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    mixed7()
    mixed5()

if __name__=='__main__':verify()
