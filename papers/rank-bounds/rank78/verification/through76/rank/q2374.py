"""Small two-parts beside 5,7,11,23. First and last digits at 11."""
from itertools import combinations, product
from math import prod, gcd
from more import legitimate
from pairs import centered
from runcrt74 import small

P = (5,7,11,23)
C = prod(P)

def valid(row):
    for x,y in combinations(row,2):
        if gcd(x,y)<=prod(p for p in P if x%p and y%p):
            return False
    return all(sum(centered(x,p)**2 for x in row)<=p-1 for p in P)

def hits():
    divs = (1,)
    for p in P:
        divs += tuple(x*p for x in divs)
    odd,even = set(),set()
    assert 3**30 > (1+256*C)**2
    for i,b,r in product(range(9),range(30),divs):
        if 3**b > (1+256*C)**2 or not legitimate(i,b,r,P,(1,)*4):
            continue
        d = 2**i*3**b*r
        if any(centered(d,p)**2>p-3 for p in P):
            continue
        (odd if not i else even).update((d,-d))
    assert (len(odd),len(even)) == (238,2032)
    triples = set()
    for a,b in product(odd,odd):
        c = -1-a-b
        if a<=b<=c and c in odd and valid((a,b,c)):
            triples.add((a,b,c))
    assert triples == {(-805,-231,1035),(-1035,-231,1265)}
    pairs = set()
    for b,a in product(even,odd):
        c = -1-a-b
        if b<=c and c in even and valid((a,b,c)):
            pairs.add((a,b,c))
    assert len(pairs)==26
    # Take b=e_2, c=e_3, a=a_1. Recover a_2,a_3 from e_1=f.
    for a,b,c in pairs:
        for f in even:
            d,g = a+b-f, a+c-f
            if d in odd and g in odd:
                assert not valid((a,d,g,f,b,c))

def verify():
    hits()
    assert not list(small(11,{5:1,7:1},[(2,0)],61,51))
    print("Six fours at 23   26 partial triples, 0 lists. Sparse 11   no small exponent pairs")

if __name__ == "__main__":
    verify()
