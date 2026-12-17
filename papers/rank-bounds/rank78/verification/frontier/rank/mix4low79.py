"""Exact allowance tests for sq:mix4low79."""
from fractions import Fraction as F

if not __debug__:raise RuntimeError('Enable assertions')

w=F(1,64)
def c(b):
    return w-F(1,b*b)

L=8*(c(10)+c(50))
def allowance(m,x):
    R=F(1,6300**2)+F(m,16)+F(1,7)+(70-m)*w-1
    C=4*c(42)+c(63)+c(175)+2*x*c(6)
    hits=c(36)+c(100) if m>=2 else 0
    return R-C-hits

def first():
    assert max(allowance(m,x) for m in range(4) for x in range(2))<F('.286')
    for m in range(3):
        for x in range(2):
            a=allowance(m,x)-x*c(150)*(m==2)
            print('m x',m,x,'active bound',a)
            assert a-L<(F('.05071') if x else F('.04199'))
            assert a<=F('.21751')<min(F('.233'),L+4*c(25))
    assert min(2*(c(30)+2*c(60)),2*c(10)+4*c(40),
               4*c(10)+2*c(20)+2*c(50),
               2*c(10)+c(40)+2*c(50),
               2*c(10)+3*c(40))>F('.05071')
    assert 2*c(10)+2*c(40)+min(c(12),3*c(9))>F('.04199')

def third():
    a=allowance(3,0)
    assert a<F('.25566')
    assert L+4*c(25)+min(3*c(40),c(30)+2*c(60))>a
    assert 2*c(10)+c(20)>c(10)+c(40)
    for fees in ([40]*16,[20]*20,[10,50]*12,
                 [10,50]*8+[20]*6,[10,50]*8+[25]*4+[10,40],[10,50]*8+[25]*4+[10,10,20]):
        best=1
        for s in range(30):
            p=2*(s%2)
            h=max(0,(s+3)//4-2)
            d=59-len(fees)-2*s-p-h
            if d<0:continue
            value=(sum(map(c,fees))+s*(c(6)+c(18))+p*c(18)+h*c(12)
                   +max(0,d-10)*c(9))
            best=min(best,value-a)
        print('size',len(fees),'excess',best)
        assert best>F('.00773')

def lifts():
    for a in (2,3):
        for eps in (-1,1):
            b=0
            for i in range(1,50):
                step=1 if i==1 else 4*5**(i-2)
                b,=[x for x in range(b,b+step*(4 if i==1 else 5),step)
                    if (7*2**(a-1)*pow(3,x,5**i)+eps)%5**i==0]
            assert b>2**80
            print('alpha, sign, least beta',a,eps,b)
            for g in range(3,50,2):
                for j in range(2,10+8*g):
                    if 7*3**j>=2**(5*a)*5**(5*g):continue
                    assert (7*2**(a-1)*3**j+eps)%5**(g-1) or (2**a*3**j*5**g+eps)%7
def seven():
    L7=12*(c(14)+c(98))
    D=F(2,16)+F(1,5)+70*w+F(1,8820**2)-1
    D-=2*c(20)+c(45)+c(245)+c(36)+c(196)+L7
    assert D<F('.01879')<2*c(56)
    assert D-2*c(6)<F('.04309')<min(F('.06186'),24*c(98)-L7,
        27*c(28)-L7,7*c(14),3*c(14)+c(42),2*c(56)+2*c(12))
    print('seven bounds',D,D-2*c(6))
if __name__=="__main__":
    first()
    third()
    lifts()
    seven()
