"""Single sparse powers with three fours and an ordinary small packet."""
from fractions import Fraction as F
from math import prod
from low79 import R,c
from project78 import project
from powers78 import cases as previous
from low79 import extra
# p, packet list (negative denotes index two), upper digit sum, first omitted valuation
rows=(
 (5,(7,11),4,9),
 (5,(7,13),3,9),
 (7,(5,11,13),2,9),
 (11,(5,7),3,7),
 (13,(5,11),1,7),
 (17,(5,7,11),1,5),
 (17,(5,-7,11),1,5),
)
def packets(J):
    return {abs(q):int(q<0)+1 for q in J}
def applies(x):
    return x.m==3 and x.S[:2]==(2,3) and x.edges<={6} and min(x.low[:2])>=2 and x.dense==1 and any(
       x.sparse=={p} and packets(J)==x.J for p,J,_,_ in rows)
def verify():
    assert __debug__
    for p,J,A,t in rows:
        j=packets(J)
        B=R(3,j)
        assert B<(p*p-2)*c(p*p)
        assert p*c(p*p)+A*(p-1)*c(p**3)>B
        assert (p,prod(j),t) in previous+extra
        assert (p,prod(j))!=(5,91) or A<=3
        assert not [r for r in project(tuple(j.items()),((p,1,A,t),),40,26) if r[0]<=3]
        print('Three fours',p,J,'allowance',B,'digit at most',A,'threshold',t,'empty')
if __name__=='__main__':verify()
