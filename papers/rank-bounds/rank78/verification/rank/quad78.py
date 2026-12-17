"""Checks for quad78. All allowances use rational arithmetic."""
from itertools import product
from fractions import Fraction as F
from smallten74 import c,w,checks


def preliminary():
    assert 24*c(30)+6*c(42)+2*c(6)-(4*F(1,16)+F(1,7)+F(1,6300**2)+65*w-1)==F(935771,158760000)
    assert 6*min(5*c(28),3*c(14)+2*c(98))>F(375,1000)
    R=F(4,16)+F(1,7)+65*w+F(1,6300**2)-1
    R-=c(56)+c(189)+c(350)+c(36)+c(100)
    R0,R1=R-3*c(42),R-2*c(42)-c(630)-2*c(6)
    D=F(294571,1000000)
    print("Initial allowances",R0,R1)
    assert R0<F(286410,10**6) and R1<F(310151,10**6)
    assert R1-c(150)<D
    assert 4*min(4*c(20)+2*c(15),4*(c(10)+c(30)),2*(c(10)+c(30))+3*c(15))>D
    assert min(6*c(20),4*(c(10)+c(50)),2*(c(10)+c(50))+3*c(20))>D/4
    a1,a2=F(279,1000),F(2805,10000)
    assert 4*sum(map(c,[10,10,50,50,25,25]))==a1
    assert 4*sum(map(c,[20,20,20,100,50]))==a2
    assert min(a1,a2)+w>D
    e=c(6)+c(18)
    assert 3*c(9)>c(12)
    assert max(R0-c(12),R1-4*c(12),R1-c(150)-3*e-2*c(18))<a1
    assert R1-4*e-2*c(12)<F(292,1000)
    delta=c(180)-c(36)
    assert min(3*c(10),c(10)+c(20)+delta)==3*c(10)
    d1=min(c(150)+3*c(10),2*c(12)+3*c(10),2*c(30)+delta,
           c(12)+c(30)+2*c(10),c(12)+c(40)+c(10)+delta)
    d2=min(d1,c(12)+c(30)+c(10)+delta)
    assert d1>F(297,10000) and d2>F(282,10000)
    assert R1-4*e<a1+F(297,10000)==a2+F(282,10000)
    print("Even endpoint minimum margin",min(a1+d1,a2+d2)+4*e-R1)
    assert 8*c(20)>6*c(25)+2*c(9)

def active_blocks():
    # x=0 by the strengthened pair grid. Count before all five-active labels.
    R=F(4,16)+F(1,7)+65*w+F(1,31500**2)-1
    R-=3*c(42)+c(56)+c(63)+c(875)+c(36)+c(500)

    cases=[('four-label phase',[40]*16,0,0),
           ('all phases longer',[20]*20,0,0),
           ('second blocks',[10,50]*12,0,0),
           ('at least six extras',[10,50]*8+[25]*6,0,0)]
    assert 18*c(20)+4*(c(10)+c(50))>F(279,1000)
    for name,charges,overlap,extra in checks(0):
        if name not in ('no tens','four extra'):
            cases.append(('four extras',[10,50]*8+[25]*4+charges,overlap,extra))
    margins={}
    for name,charges,overlap,extra in cases:
        for s in range(29):
            room=57-2*s-2*(s%2)-len(charges)
            if room<0:continue
            spent=s*(c(6)+c(18))+2*(s%2)*c(18)+sum(map(c,charges))+extra
            need=max(0,(s+3)//4-overlap)
            for a in range(1+(need>0)):
                m=max(1,need-1) if a else need
                if room<m:continue
                total=spent+(m-a)*c(12)+a*c(750)+max(0,room-m-3)*c(9)
                margins[name]=min(margins.get(name,1),total-R)
    assert len(margins)==5
    for name,g in sorted(margins.items()):
        print('Block margin', name, g)
        assert g>0


def final_exponents():
    assert 77<9**2 and 8**5<3**10 and 5**5<3**8
    for a,eps in product((2,3),(-1,1)):
        h=0
        for i in range(1,50):
            d=1 if i==1 else 4*5**(i-2)
            test=[h+k*d for k in range(4 if i==1 else 5)
                  if (7*2**(a-1)*pow(3,h+k*d,5**i)+eps)%5**i==0]
            assert len(test)==1
            h=test[0]
        print('Least beta at modulus 5^49', a,eps,h)
        assert h>2**78
        for g in range(3,50,2):
            for b in range(2,10+8*g):
                if 7*3**b>=2**(5*a)*5**(5*g):continue
                if (7*2**(a-1)*3**b+eps)%5**(g-1):continue
                assert (2**a*3**b*5**g+eps)%7


def verify():
    preliminary()
    active_blocks()
    final_exponents()
    print('Mixed five with four fours and one seven-packet excluded.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    verify()
