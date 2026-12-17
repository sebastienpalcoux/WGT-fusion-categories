"""Rank 78, two packets beside mixed five without three."""
from fractions import Fraction as F
from itertools import product


def applies(x):
    return (x.m==4 and x.S[:3]==(2,5,7) and len(x.S)==4
            and x.S[3] in (11,13) and x.J=={7:1,x.S[3]:1}
            and x.edges=={10})


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    w=F(1,64)
    def c(b):return w-F(1,b*b)
    for q,z,cap in ((11,55,3840),(13,13,433)):
        r=(F(1,7700**2)+F(4,16)+F(1,7)+F(1,q)+(66-q)*w-1
           -6*c(56)-2*c(z)-c(100)-F(1668,10000))
        print(q,'allowance',r)
        assert r<F(cap,10**5)<F(3866,10**5)
    assert 2*c(10)+c(20)>F(433,10**5)
    assert min(4*c(40),2*c(10)+c(20)+c(64))>F(3840,10**5)
    records=[(a,g,s) for a,g,s in product(range(2,62),range(3,32,2),(-1,1))
             if (2**(a-1)*77-s)%25==(2**a*5**g*11-s)%7==(2**a*5**g*7-s)%11==0]
    assert records==[(10,27,-1),(30,7,-1),(50,17,-1)]
    print('Exponent residues',records)


if __name__=='__main__': verify()
