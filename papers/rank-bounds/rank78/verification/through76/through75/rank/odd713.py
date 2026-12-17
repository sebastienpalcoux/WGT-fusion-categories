"""Lift the seven ternary residue triples of the two-packet test."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd
import pair13


def lift(rows,n,k):
    """Use exponent period n and truncation at k (three) or two (five)."""
    old=n//3
    W=3**k*25*gcd(3**n-1,5**n-1)
    assert pow(3,n+k,W)==3**k and pow(5,n+2,W)==25

    def options(a,r,t):
        if a<r:
            return (a,)
        return tuple(u for u in range(r,n+t) if (u-a)%old==0)

    def atoms(term):
        a,b,c=term
        for i,j in product(options(a,k-1,k),options(b,2,2)):
            yield c*pow(3,i,W)*pow(5,j,W)%W,(i,j,c)

    out=set()
    for X,Y,Z in rows:
        third=defaultdict(list)
        for z,C in atoms(Z):
            third[z].append(C)
        for (x,A),(y,B) in product(atoms(X),atoms(Y)):
            for C in third[(-1-x-y)%W]:
                out.add((A,B,C))
    return out


def exact_triples():
    rows=pair13.eight(return_rows=True)
    W=pair13.W
    assert pow(3,122,W)==9 and pow(5,122,W)==25
    relevant=set().union(*rows)
    preimages=defaultdict(set)
    for a,b,c in product(range(122),range(122),(-91,-13,-7,-1,1,7,13,91)):
        z=3**a*5**b*c%W
        if z in relevant:
            preimages[z].add((a,b,c))
    assert relevant==set(preimages)
    rows={T for X in rows for T in product(*(preimages[x] for x in X))}
    counts=[len(rows)]
    for n,k in [(360,3),(1080,4),(3240,5)]:
        rows=lift(rows,n,k)
        counts.append(len(rows))
    assert counts==[7,5,5,5]
    assert all(0<=a<5 for T in rows for a,b,c in T)
    assert (1+91*3**4)**2<5**12
    out=set()
    for row in rows:
        if any(b>=12 for a,b,c in row):
            continue
        d=tuple(sorted(3**a*5**b*c for a,b,c in row))
        if sum(d)==-1:
            out.add(d)
    assert out=={(-351,-105,455),(-105,-91,195),(-2275,-351,2625),(-2835,-91,2925)}
    print('Signed triples after lifting',counts)
    print('Exact signed triples',sorted(out))
    return out


def verify():
    triples=exact_triples()
    assert all(min(map(abs,T))<=351 for T in triples)
    assert 2*351*4<3125
    gaps=[]
    for c in range(1,5):
        for h in range(5-c):
            lo=Fraction(c,125)+Fraction(h,3125)
            hi=lo+Fraction(4-c-h,78125)
            def distance(d):
                x=lo*d
                t=x.numerator//x.denominator
                return max(0,min(x-t,t+1-hi*d))
            for T in triples:
                gap=sum(distance(abs(d))**2 for d in T)-Fraction(6,5)*hi+lo**2
                assert gap>0
                gaps.append(gap)
    assert len(gaps)==40
    print('Sparse five interval comparisons',len(gaps),'minimum gap',min(gaps))


if __name__=='__main__':
    verify()
