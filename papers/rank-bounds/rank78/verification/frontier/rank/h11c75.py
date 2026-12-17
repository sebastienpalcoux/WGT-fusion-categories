"""Companions in a four-position proper set at eleven on 23511."""
from itertools import product
from math import gcd

def verify():
    n=60
    L=16*9*25*gcd(2**n-1,3**n-1,5**n-1)
    assert all(pow(p,a+n,L)==pow(p,a,L) for p,a in ((2,4),(3,2),(5,2)))
    assert L%11==0
    X={(s*pow(3,i,L)*pow(5,j,L)%L,s)
       for i,j,s in product(range(2,62),range(2,62),(-1,1))
       if (s*pow(3,i,L)*pow(5,j,L)+1)%11==0}
    assert len(X)==720
    for u,v in ((3,5),(5,3)):
        for a in range(3,64):
            p=pow(2,a,L)
            Y=[(t*p*2*pow(u,k,L)%L,t) for k,t in product(range(2,62),(-1,1))
               if (t*p*2*pow(u,k,L)+1)%11==0]
            Z=[r*p*pow(v,l,L)%L for l,r in product(range(2,62),(-1,1))
               if (r*p*pow(v,l,L)+2)%11==0]
            for (y,t),z in product(Y,Z):
                assert ((1-y-4*z)%L,-t) not in X
    print("Companions at eleven on 23511",len(X),"odd terms, solutions 0")

if __name__=="__main__":
    verify()
