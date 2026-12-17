from itertools import combinations,product,combinations_with_replacement
from collections import defaultdict,Counter
from functools import cache
from math import gcd,prod
from qmom77 import modulus
from pairs import centered
P=(7,11,13);C=prod(P)
def elig(a,b,c):
    factors=2**a,3**b,gcd(c,7),gcd(c,11),gcd(c,13)
    if sum(v>1 for v in factors)<2:return False
    x=2**a*3**b*c
    return all(not x%p or (2*x>p*max(factors) and centered(-x,p)**2<=(1 if p==7 else p-3)) for p in P)
def fits(D):
    return all(sum(centered(x,p)**2 for x in D)<=p-1 for p in P)
def compat(a,b):
    return gcd(a,b)>1 and 2*gcd(a,b)>prod(p for p in P if a*b%p)
def preparation():
    classes = [(a,b) for a,b in product(range(2,62),repeat=2)
            if any(all((2**a*3**b*(C//p)+s)%p==0 for p in P) for s in (1,-1))]
    print('exponent classes',classes)
    assert len(classes)==10
    assert min(2**a*3**b for a,b in classes)==2**26*3**7
    assert all(a>=14 or (a==2 and b>=25) for a,b in classes)
    assert (4*143)**6 < 7**4*4*3**25*C
    signed = [s*c*3**b for b,c,s in product(range(14),(1,7,11,13,77,91,143,1001),(-1,1))
              if 3**b<=(C+1)**2 and elig(0,b,c)]
    assert 3**14>(C+1)**2
    triples = [t for t in combinations_with_replacement(signed,3)
        if sum(t)==-1 and fits(t) and all(compat(x,y) for x,y in combinations(t,2))]
    print('signed odd degrees',len(signed),'triples',len(triples))
    assert not triples
def test(n=60):
    L,h,g=modulus(n)
    assert L%C==0
    O=defaultdict(list);E=defaultdict(list)
    for a,b,c in product(range(n+h),range(n+g),(1,7,11,13,77,91,143,1001)):
        if not elig(a,b,c):continue
        x=2**a*3**b*c
        for s in (-1,1):
            (E if a else O)[s*x%L].append((a,b,c,s))
    print('lists',L,h,g,len(O),len(E))
    @cache
    def K(x):
        return tuple(centered(-x,p)for p in P)
    def pair(x,y):
        t=gcd(x,y,L)
        return (t%2**h==0 or t%3**g==0 or (t>1 and 2*t>prod(p for p in P if x*y%p)))
    R=defaultdict(list)
    for x,y in combinations_with_replacement(O,2):
        if pair(x,y):
            R[(x+y)%L].append((x,y))
    print('pairs',sum(map(len,R.values())))
    rows=set()
    many=Counter()
    for A in O:
        u=-1-A
        for E1 in E:
            F=(u-E1)%L
            if F not in E:continue
            many['EF']+=1
            if any(a+e+f!=1 for a,e,f in zip(K(A),K(E1),K(F))):continue
            for B,C1 in R.get((F-E1)%L,()):
                many['pairs']+=1
                if any(b+c!=f-e for b,c,e,f in zip(K(B),K(C1),K(E1),K(F))):continue
                X=A,B,C1,E1,F
                if any(not pair(a,b) for a,b in combinations(X,2) if a in O):continue
                if not pair(E1,F):continue
                if not fits(X):continue
                many['profiles']+=1
                for V in product(O[A],O[B],O[C1],E[E1],E[F]):
                    rows.add(V)
    print('counts',many,len(rows),flush=True)
    print(sorted(rows)[:4]);return rows
def verify():
    preparation()
    rows=test()
    assert len(rows)==2
    for A,B,Y,E,F in rows:
        assert all(a<4 and b<2 for a,b,c,s in (B,E,F))
        b,e,f=[s*c*2**a*3**j for a,j,c,s in (B,E,F)]
        assert abs(f-e-b)==351
        assert 351%7 and 351**6 < 7**4*2**26*3**7*C
    print('two patterns both force degree 351')
if __name__=='__main__':verify()
