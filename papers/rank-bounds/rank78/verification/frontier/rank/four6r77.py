"""Four prime factors with six fours at rank 76."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd
from dual75 import records
from sparse76 import few


def packet13():
    # Signed odd and even hits. Use the common period and modulus for 2,3,5.
    R=16*9*25*gcd(2**60-1,3**60-1,5**60-1)
    assert R==6814407600
    for p in (2,3,5):
        assert pow(p,64,R)==pow(p,4,R)

    def terms(omit,even):
        choices=[range(1,64) if p!=omit and (even or p!=2) else [0] for p in (2,3,5)]
        for i,j,k in product(*choices):
            v=2**i*3**j*5**k*(1 if omit==13 else 13)
            for sign in (-1,1):
                if (sign*v+1)%omit==0:
                    yield sign*v%R,sign

    odd={p:set(terms(p,False)) for p in (3,5,13)}
    even={p:{v for v,_ in terms(p,True)} for p in (3,5,13)}

    def by_shift(p):
        table=defaultdict(list)
        for (u,sign),v in product(odd[p],even[p]):
            table[(u-v)%R].append((u,sign))
        return table

    L=by_shift(3)
    H=by_shift(5)
    ans=set()
    for t in L.keys()&H.keys():
        for (x,i),(y,j) in product(L[t],H[t]):
            z=(2*t-1-x-y)%R
            if (z-t)%R not in even[13]:continue
            for k in (-1,1):
                if (z,k) in odd[13]:
                    ans.add((t,(x+R//2)%R-R//2,(y+R//2)%R-R//2,z,i,j,k))
    assert ans=={(195,-325,39,675,-1,1,1),(1755,-325,3159,675,-1,1,1)}
    print('Packet thirteen, odd residues with signs',sorted(ans))


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    packet13()
    case=records((2,3,7,11),60,1,1,[0]*4,[None])
    assert len(case[-1])==2 and not records((2,3,7,11),180,*case)[-1]
    print('Dual (7,11): lengths 2,0 at 60,180')
    w=F(1,64)
    def c(b):return w-F(1,b*b)
    v=F(1,10**8)
    R=v+F(6,16)+69*w-1
    for p,q in ((5,11),(5,13),(7,11)):
        H=2*(c(72)+c(8*p**3)+c(8*q**3))-v
        assert H<7*c(72)
        T=R-H-2*c(9)
        assert T<F(35321,100000)
        assert T<p*c(p*p)+(2*q-1)*c(q*q)
        assert T<13*c(p*p)+q*c(q*q)
        assert T<23*c(q*q)
        if p==5:
            assert not list(few(p,2,2,q,{},high=(112,112)))
        print('Dual',p,q,'allowance',T)
    assert R<F(11091,100000)+10*c(25)+13*c(169)
    H=2*(c(72)+c(200)+c(8*11**3))-v
    assert H<7*c(72)
    L=F(1668,10000)
    E=R-H-L-11*c(121)
    assert E<min(F(3516,100000),4*c(40),c(30)+2*c(60),2*c(10)+c(20))
    E=R+F(1,13)-13*w-7*c(72)-L-c(52)
    assert E<F(3814,100000)
    assert E-c(12)<min(F(3516,100000),3*c(10)+c(20))
    assert E<min(4*c(40),c(30)+2*c(60),2*c(10)+c(40)+c(80))
    print('Mixed five with packet 13',E,E-c(12))


if __name__=='__main__':
    verify()
