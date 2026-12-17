"""At six fours, the doubled seven and two simultaneous single primes."""
from itertools import permutations,product
from collections import defaultdict
from math import gcd

def verify():
    n=240
    L=9*11*17*gcd(*(x**n-1 for x in (3,11,17)))
    assert L%(5*7)==0
    assert all((q**(b+n)-q**b)%L==0 for q,b in ((3,2),(11,1),(17,1)))
    assert L==4578654981700800
    threes={pow(3,u,L) for u in range(1,n+2)}
    by_residue=defaultdict(list)
    for modulus in (11,17,5*11,5*17,7*11,7*17):
        for t in threes:
            by_residue[modulus,t%modulus].append(t)
    out=defaultdict(set)
    for a,b in product(range(2,n+2),repeat=2):
        P,p=pow(11,2*a-1,L),pow(11,a-1,L)
        Q,q=pow(17,2*b-1,L),pow(17,b-1,L)
        for omit in permutations((3,11,17)):
            def parts(r,first=False,second=False):
                # Each nonomitted part is either full, or p^{a-1}
                # (the latter option is unavailable on the first term).
                return product((1,) if r==11 else (P,) if first else (P,p),
                               (1,) if r==17 else (Q,) if first or second else (Q,q))
            opts=product(parts(omit[0],True),parts(omit[1],second=True),parts(omit[2]))
            def match(m,z):
                if m==0 and (1+z)%7:return False
                if m==1 and (1+z)%5:return False
                return not (z+1)%omit[m]
            r=omit.index(3)
            i,h=(i for i in range(3)if i!=r)
            for (x,y),(u,v),(j,k) in opts:
                for sign in (-1,1):
                    base=(-5*x*y%L,sign*7*u*v%L,-sign*35*j*k%L)
                    if not match(r,base[r]):continue
                    def allowed(j):
                        m=omit[j]*(7,5,1)[j]
                        return by_residue[m,pow(-base[j],-1,m)]
                    Z={t*base[h]%L for t in allowed(h)}
                    if not Z:continue
                    for t in allowed(i):
                        z=t*base[i]%L
                        z2=-(1+z+base[r])%L
                        if z2 not in Z:continue
                        D=list(base)
                        D[i]=z
                        D[h]=z2
                        out[a,b,D[0]].add((sign,omit,D[1],D[2]))
    assert not out
    print("Single 11,17 and doubled 7",len(out),"triples, opposite-sign pairs 0")

if __name__=='__main__':
    verify()
