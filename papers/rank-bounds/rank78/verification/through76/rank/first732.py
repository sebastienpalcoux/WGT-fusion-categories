"""A principal five intersection with the complete seven and eleven packets."""
from fractions import Fraction as F
from mixed5 import quartets
from itertools import product

def verify():
    _,rows=quartets(11,1,60)
    assert len(rows)==11
    hit=[row for row in rows if any(c==1 for a,b,c in row)]
    print('quartets meeting both at one position',hit)
    assert hit==[[(0,1,77),(5,0,77),(3,2,77),(5,5,1)]]
    X=[-231,2464,5544,-7776]
    assert sum(X)==1
    for modulus in (128,729):
        masks=[I for I in product((0,1),repeat=4)
                 if (sum(i*x for i,x in zip(I,X))-1)%modulus==0]
        print('contributing subsets',modulus,masks)
        assert masks==[(1,1,1,1)]
    for a in (6,7):
        M=2**a*3**5*385
        assert not any(all((M//p+t)%p==0 for p in (7,11)) for t in (-1,1))
    w=F(1,64)
    c=lambda b:w-F(1,b*b)
    R=F(1,10**8)+F(1,4)+F(1,7)+F(1,11)+52*w-1
    for x in (0,1):
        paid=20*c(10)+3*c(40)+5*c(42)+3*c(110)+2*x*c(6)+(1+x)*c(12)
        print('x =',x,'allowance',R-paid,float(R-paid))
        assert R-paid<F('0.024')
if __name__=='__main__':verify()
