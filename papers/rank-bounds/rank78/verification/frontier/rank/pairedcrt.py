"""Simultaneous lifting for one or two active groups and a larger isolated prime."""
from itertools import product

def odd_powers(p,upper,start=None):
    x=p**3 if start is None else start
    while x<=upper:
        yield x
        x*=p*p

def divisors(p,V,start=None):
    assert V>0
    x=p**3 if start is None else start
    while V%x==0:
        yield x
        x*=p*p

def candidates(U,p,q,s):
    # P=p^{2a-1}, Q=q^{2b-1}.  Leading constant c at p.
    for c in (1,2):
        for P in odd_powers(p,(c+1)*U):
            for Q in divisors(q,U*P-s):
                if P<Q:
                    yield P,Q,c
        for Q in odd_powers(q,(c+1)*U):
            for P in divisors(p,c*U*Q-s):
                if Q<P:
                    yield P,Q,c
    # Extra lower digit 1/L, L<P, and coefficient 1 at P.
    for L in odd_powers(p,3*U):
        for P in odd_powers(p,(2*U+1)*L,L*p*p):
            for Q in divisors(q,U*P-s):
                if P<Q:
                    yield P,Q,1+P//L
        for Q in odd_powers(q,(2*U+1)*L):
            if Q>L:
                for H in divisors(p,U*Q-s,p*p):
                    P=H*L
                    if P>Q:
                        yield P,Q,1+H
    for Q in odd_powers(q,3*U):
        for H in divisors(p,U*Q-s,p*p):
            for L in odd_powers(p,(2*U+1)*Q):
                if L>Q:
                    yield L*H,Q,1+H

def test(q):
    trials=0
    for a,b,s in product(range(3,31),range(2,20),(1,-1)):
        U=2**a*3**b*7
        for P,Q,c in candidates(U,5,q,s):
            trials+=1
            assert (c*U*Q-s)%P or (U*P-s)%Q
    return trials

def verify():
    counts=[test(q) for q in (11,13)]
    assert counts==[2328,2167]
    print("Simultaneous sparse lifts at five and a larger prime",counts,"solutions 0")

if __name__=="__main__":
    verify()
