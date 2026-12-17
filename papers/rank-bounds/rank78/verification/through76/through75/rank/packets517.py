"""Six fours, sparse five and ordinary seventeen, through rank 75."""
from fractions import Fraction as F
from itertools import combinations,product
from math import gcd,isqrt

def v3(t):
    assert t
    r=0
    while t%3==0:
        r+=1
        t//=3
    return r

def center(x,p):
    return (x+p//2)%p-p//2

def test(a):
    P=5**(2*a-1)
    R=isqrt(P+P//5-1)
    L=16*9*gcd(2**48-1,3**48-1)
    assert L%(16*9*5*7*17)==0
    assert pow(2,52,L)==16 and pow(3,50,2*L)==9
    cs=[i*j*k*t for i,j,k,t in product([5**u for u in range(a)]+[P],(1,7),(1,17),(1,-1))]
    def signed(c,u,v):
        d=c*2**u*3**v
        if abs(center(d,7))>2 or abs(center(d,17))>3:return
        z=1
        while c%5==0:
            z*=5
            c//=5
        m=max(2**u,3**v,z,7 if c%7==0 else 1,17 if c%17==0 else 1)
        if d%7 and 2*abs(d)<=7*m:return
        if d%17 and 2*abs(d)<=17*m:return
        return d
    def single(d):
        return d and abs(d)>=P-R and abs(center(d,P))<=R
    def odd(d):
        b=v3(d)
        c=d//3**b
        return c in cs and signed(c,0,b) and single(d)
    # Eight odd labels. Here we need only the case of digit sum one.
    free=[x for x in cs if odd(x)]
    assert len(free)==4
    for x in free:
        for b,c in product(range(v3(1+x)+1),cs):
            y=c*3**b
            if odd(y):
                assert -1-x-y==0 or not odd(-1-x-y)
    # Four odd labels. For P=125 allow either digit sum.
    raw=[set(),set()]
    for c,u,v in product(cs,range(52),range(50)):
        d=signed(c,u,v)
        if not d: continue
        if P!=125 and u==v==0 and not single(d):continue
        raw[u>0].add(d%(L if u else 2*L))
    tested=0
    for primes in combinations((3,5,7,17),3):
        allowed=[[{d for d in s if (d+1)%p==0 and all(d%q==0 for q in primes if q!=p)}
                   for p in primes] for s in raw]
        for x in product(*allowed[0]):
            t=(1+sum(x))//2
            tested+=1
            assert not all((v-t)%L in admissible for v,admissible in zip(x,allowed[1]))
    return (P,len(free),tested)

def verify():
    w=F(1,64)
    c=lambda d:w-F(1,d*d)
    A=F(1,10**8)+F(6,16)+F(1,17)-1
    R=[A+F(j,7)+(51-7*j)*w-(j-1)*2*c(42) for j in (1,2)]
    H=F(9183,100000)
    D=5*c(25)+4*c(125)
    high=c(512)
    assert 6*c(56)-F(1,10**8)>H
    assert D<10*c(25) and high<F(2256,100000)<2*high
    assert max(R)<min(H+high+13*c(25),7*c(56)+high+D+c(102))
    assert max(R)<H+high+10*c(125)+2*(c(6)+c(150))
    assert R[0]<H+high+D+2*c(21)
    assert F(2256,100000)<2*high
    assert R[1]<H+F(2256,100000)+D+c(25)+2*(c(6)+c(150))
    assert 0<2*(c(6)+c(150))<c(25)
    print('Sparse five beside seven and seventeen')
    for a in (2,3):
        print('P, three-free choices and tested odd triples',*test(a),'survivors 0')

if __name__=='__main__':
    verify()
