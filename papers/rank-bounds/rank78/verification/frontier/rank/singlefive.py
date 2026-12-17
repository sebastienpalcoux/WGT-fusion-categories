"""Support {2,3,5,7}; packet at 5, one active per nontrivial phase at isolated 7."""
from itertools import product
from math import gcd
from pairs import centered

def verify():
    n=180
    L=16*27*7*gcd(2**n-1,3**n-1,7**n-1)
    assert L%(16*27*5*7)==0
    assert all((q**(b+n)-q**b)%L==0 for q,b in ((2,4),(3,3),(7,1)))
    # Signed terms include the coefficient 2 of E.
    E={s*2**(i+1)*3**w*5%L for i,w,s in
       product(range(3,n+4),range(2,n+3),(-1,1))}
    threes=[s*3**b for b,s in product(range(1,n+3),(-1,1))]
    five_threes=[5*z for z in threes if abs(centered(5*z,7))<=2]
    for a in range(2,n+2):
        P=7**(2*a-1)
        C={z*7**(a-1)%L for z in five_threes}
        for y in threes:
            if (y*P+1)%5:
                continue
            H=-(1+5*P+y*P)%L
            assert all((H-z)%L not in E for z in C)
    print("Single 7 with packet 5",n,len(E),"survivors 0")

if __name__=='__main__':
    verify()
