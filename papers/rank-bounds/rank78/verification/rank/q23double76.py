"""Six fours with packet primes 5,7,11,23 and a doubled seven."""
from itertools import combinations, product
from math import gcd, prod

from more import period
from pairs import centered
from q2375 import lists


P = (5,7,11,23)


def four_odd():
    S = P[:-1]
    L = period(60)
    A,E = lists(60,S)
    A = {x:d for x,d in A.items() if x%5 in (0,4) and x%7 in (0,6)}
    E = {x:d for x,d in E.items() if x%5 in (0,4) and x%7 in (0,6)}
    mult = {x for x,D in (A|E).items() if any(c%23==0 for a,b,c,t in D)}
    H = 16*27*prod(S)
    def valid(row):
        for x,y in combinations(row,2):
            g = gcd(H,x,y)*(23 if x in mult and y in mult else 1)
            if g%16 and g%27 and g<=prod(p for p in S if x%p and y%p):
                return False
        return sum(centered(x,11)**2 for x in row)<=10
    odd7 = [x for x in A if x%7 and not x%5]
    odd5 = [x for x in A if x%5 and not x%7]
    even5 = [x for x in E if x%5 and not x%7]
    triples = 0
    matches = 0
    for a,e in product(odd7,even5):
        f = (-1-a-e)%L
        if f not in E or f%35 or not valid((a,e,f)):
            continue
        triples += 1
        for b in odd5:
            d = (a+e-b)%L
            c = (b+f-e)%L
            if c not in A or d not in E or not valid((a,b,c,d,e,f)):
                continue
            z = (1-a-d)%L
            if (b+e-2*z-1)%L==0:
                matches += 1
    return len(A),len(E),triples,matches


def eight_odd():
    C = prod(P)
    assert 3**18 > (1+C)**2
    odd = []
    for d in range(1,C+1):
        if C%d:
            continue
        for i in range(18):
            if 3**i > (1+C)**2:
                continue
            x = d*3**i
            top = max([3**i]+[p for p in P if d%p==0])
            if any(x%p and (2*x<=p*top or centered(x,p)**2>p-3) for p in P):
                continue
            odd.extend((x,-x))
    X = [x for x in odd if x%5==0 and x%7==6]
    Y = [x for x in odd if x%5==4 and x%7==0]
    Z = {x for x in odd if x%35==0}
    triples = []
    for x,y in product(X,Y):
        z = -1-x-y
        if z not in Z:
            continue
        if any(gcd(h,g)<=prod(p for p in P if h%p and g%p)
               for h,g in combinations((x,y,z),2)):
            continue
        triples.append((x,y,z))
    return triples


def verify():
    counts = four_odd()
    triples = eight_odd()
    assert counts == (500,25542,21,0)
    assert triples == [(1035,-231,-805)]
    x,y,z = triples[0]
    assert centered(x,11)**2 + 3*(centered(y,11)**2+centered(z,11)**2)>10
    print("Doubled seven with 5,11,23",counts,triples)


if __name__ == "__main__":
    verify()
