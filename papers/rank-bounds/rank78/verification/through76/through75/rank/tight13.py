"""Additional restrictions on three complete packets."""
from itertools import combinations, product
from math import gcd, prod
from more import five_quartets, period, centered

L = period(36)


def k(d,p):
    return centered(-d,p)


def proper_five():
    crt = []
    for A,B,sign in product(range(12),range(12),(-1,1)):
        M = 2**A*3**B*455
        if all((M//p+sign) % p == 0 for p in (5,7,13)):
            crt.append((A,B,sign))
    assert crt == [(0,4,-1)]
    # Record every exponent representative of each possible degree.
    coordinates = {}
    for a,b,c in product(range(40),range(39),(1,7,13,91)):
        d = (2**a*3**b*c) % L
        assert d not in coordinates or coordinates[d] == (a,b,c)
        coordinates[d] = (a,b,c)

    possible = []
    five = [R for R in five_quartets() if all(abs(k(d,7)) <= 1 for d in R)]
    assert len(five) == 6
    for row in five:
        R = tuple(sorted(coordinates[x] for x in row))
        exponents = [a % 36 for a,b,c in R if a]
        assert len(set(exponents)) == 3 and all(a % 12 for a in exponents)
        if any(gcd(x,y,16*27*5*7*13) <= prod(q for q in (5,7,13) if x % q and y % q)
               for x,y in combinations(row,2)):
            continue
        if any(b == 0 and c in (7,13) for a,b,c in R):
            continue
        possible.append(R)
    assert sorted(possible) == [
        ((0,2,91),(1,4,13),(3,4,7),(6,0,91)),
        ((0,2,91),(1,36,7),(6,0,91),(9,36,13))]


def two_patterns():
    odd, even = {},{}
    for p in (7,13):
        C = 455//p
        odd[p] = {s*3**b*C % L for b,s in product(range(1,39),(-1,1))
                  if k(s*3**b*C,p) == 1}
        even[p] = {s*2**a*C % L for a,s in product(range(1,40),(-1,1))
                   if k(s*2**a*C,p) == 1}
    odd[5], even[5] = {819}, {5824}
    rows = []
    for i,j,l in ((5,7,13),(5,13,7),(7,13,5)):
        for e,f,a in product(even[i],even[j],odd[l]):
            if (1+a+e+f) % L == 0:
                for b,c in product(odd[i], odd[j]):
                    if (b-c-e+f) % L == 0:
                        rows.append((i,j,l)+tuple(centered(t,L) for t in (e,f,a,b,c)))
    assert rows == [(7,13,5,-260,-560,819,195,-105)]


def verify():
    proper_five()
    two_patterns()
    print("Three packets 5,7,13   restricted quartets 2   paired patterns 1")


if __name__ == '__main__':
    verify()

