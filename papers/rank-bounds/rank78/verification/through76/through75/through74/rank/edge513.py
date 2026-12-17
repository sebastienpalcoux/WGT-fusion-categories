"""Supplementary tests at mixed five with ordinary seven and thirteen."""
from itertools import combinations, combinations_with_replacement, product
from math import gcd


def verify():
    crt = [(a,b,s) for a,b,s in product(range(12),range(12),(1,-1))
           if all((2**a*3**b*(455//p)+s)%p==0 for p in (7,13))]
    assert set(a for a,b,s in crt)=={0,6}
    assert 3**12 > 456**2
    degrees = set()
    for b,c,s in product(range(12),(1,5,7,13,35,65,91,455),(1,-1)):
        d = 3**b*c
        if sum(d%p==0 for p in (3,5,7,13))>=2:
            degrees.add(s*d)
    rows = []
    for x,y in combinations_with_replacement(sorted(degrees),2):
        z = -1-x-y
        if z<y or z not in degrees:
            continue
        T = x,y,z
        if sum(t<0 for t in T)!=2:
            continue
        if any(gcd(i,j)==1 for i,j in combinations(T,2)):
            continue
        if any(sum(t%p!=0 for t in T)!=1 for p in (7,13)):
            continue
        if any(t%7 and t%13 for t in T):
            continue
        rows.append(T)
    assert len(degrees)==162 and rows==[(-351,-105,455),(-105,-91,195)]
    for U,V,W in combinations_with_replacement(rows,3):
        for y in set(U)&set(V)&set(W):
            S = 1+sum(t*t for t in U+V+W)-2*y*y
            assert S%16==8
    print("Packets 7,13   mixed five   odd list 162   two triples   odd square sum 8 modulo 16")


if __name__=='__main__':
    verify()
