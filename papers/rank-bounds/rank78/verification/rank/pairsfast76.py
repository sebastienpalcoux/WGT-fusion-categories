"""Sparse 5 and 13 with a packet at 7, rank 75. Run beside pairs.py and more.py."""
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, isqrt
from collections import defaultdict
from more import period
from pairs import exponent_pairs, centered

def test(a,b,n=36):
    P,Q=5**(2*a-1),13**(2*b-1)
    U,V=5**a,13**b
    L=period(n)
    assert L%(5*7*13)==0
    lists=defaultdict(list)
    for (r,s),u,v in product(exponent_pairs(n),[5**h for h in range(a)]+[P],[13**h for h in range(b)]+[Q]):
        d=(2**r)*(3**s)*u*v
        parts=[x for x in (2**r,3**s,u,v) if x>1]
        if len(parts) not in (2,3):continue
        if 2*d<=7*max(parts):continue
        k=centered(-2*d,7)
        if abs(k)>2:continue
        if not r and abs(k)==1:continue
        if (not r or not s) and (v<Q and 2*u*v<=V):continue
        if r<4 and s<3:
            if d<Q-isqrt(Q+Q//13-1):continue
            if centered(d,Q)**2>Q+Q//13-1:continue
        D=(k//abs(k))*d%L
        lists[(not not r,abs(k))].append(D)
    A,B,C=map(lambda z:set(lists[z]),((False,2),(True,2),(True,1)))
    for x,y in product(A,B):
        z=(1-x-y)%L
        if z not in C:continue
        if min(gcd(h,g,L) for h,g in combinations((x,y,z),2))<4:continue
        assert gcd(x,y,z,L)>1
    return a,b,len(A),len(B),len(C)

def verify():
    from pairsfast import project
    X=project(5,13,7,1,12,6,2,1)
    assert len(X)==12 and all(alpha==2*h for alpha,beta,h,k,s in X)
    print("j7=1 classes",len(X),"alpha = 2a−2 mod 12")
    assert 13**3>14*125
    data=test(2,2)
    assert data==(2,2,62,2501,2501)
    print("P=125, Q=2197",data[2:],"effective triples",0)
    w=F(1,64)
    def c(b):
        return w-F(1,b*b)
    tiny=F(1,10**8)
    R=lambda j:tiny+F(6,16)+F(j,7)+(68-7*j)*w-1-F(2256,100000)-13*c(169)
    H4=6*c(112)-tiny
    H8=7*c(112)
    assert R(1)<9*c(25)+min(H4+2*c(25),H8+c(25))
    assert R(2)<H4+2*c(42)+17*c(25)
    assert R(2)<H8+2*c(42)+min(10*c(125),5*c(25)+4*c(125)+c(50))
    M=16*9*125*7*2197
    assert (F(1,448)+F(2,2000)+F(1,M))/2<F(1,600)
    assert F(1,M)+F(1,448)+F(1,600)<F(1,250)
    H=2*c(448)+4*c(2000)-tiny
    e=2*(c(6)+c(150))
    assert 0<e<c(50)
    assert R(2)<H+2*c(250)+10*c(125)
    delta=H+2*c(250)+5*c(25)+4*c(125)+c(50)+e-R(2)
    assert delta>F(17,100000)
    print("two digits, margin",delta)

if __name__=="__main__":
    verify()
