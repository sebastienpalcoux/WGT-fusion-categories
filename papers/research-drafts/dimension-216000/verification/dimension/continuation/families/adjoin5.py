"""Add a squared prime to the fifth multiple. Inherits profile bounds from adjoin."""
from collections import Counter
from itertools import product
from math import prod
from adjoin import ch, primes, base, profiles, N

def extra():
    for pos in (False, True):
        for a,b,c,e in product((0,*range(4,7-pos)),(0,3,4),(5,),(0,2,3,4)):
            x=(a,b,c,e)
            if (pos and a==0) or x.count(0)>1:continue
            m=prod(t**(h//2) for t,h in zip(base,x))
            L=prod(t**(h%2) for t,h in zip(base,x))
            assert N%m==0
            yield pos,x,m,L

if __name__=='__main__':
    assert __debug__
    P=[p for p in primes if profiles(N,p)]
    assert P==[11,13,17]
    initial=Counter()
    K=Counter()
    for pos,x,m,L in extra():
        initial['positive' if pos else 'ordinary']+=1
        for p in P:
            for prof in profiles(m,p):
                K[p,0]+=1
                if not ch.mixed(m*p,L,pos,p,*prof):continue
                K[p,1]+=1
                if not ch.intersections(m*p,L,pos,p,*prof):continue
                K[p,2]+=1
                print('residual',pos,x,p,prof)
    print('Exponent choices',sorted(initial.items()))
    print('p generated mixing intersections')
    for p in P:print(p,*(K[p,i] for i in range(3)))
    assert sum(K[p,2] for p in P)==0
