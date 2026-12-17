from mixed5 import quartets,seven
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
from math import gcd
from pairs import centered
from more import period


def two_pairs(places,rows):
    L,H = period(36),16*27*35*13

    def k(d,p=7):
        return centered(-d,p)

    def pair(x,y):
        g = gcd(x,y,H)
        goal = 7*(13 if x%13 and y%13 else 1)
        return g%16==0 or g%27==0 or 2*g>goal

    code = places[1]
    odds = [x for x in code if x%2]
    evens = [x for x in code if not x%2]
    assert (len(odds),len(evens))==(25,1502)
    groups = defaultdict(list)
    for x in evens:
        a = code[x][0]
        groups[a if a<4 else 4+(a-4)%36].append(x)
    for row in rows:
        R = [2**a*3**b*c%L for a,b,c in row]
        U, = [d for d in R if d%7]
        assert abs(k(U))==1
        limit = 12-sum(k(v,13)**2 for v in R)
        target = -1-k(U)*k(U,13)
        eq = 1-k(U)*U
        other = defaultdict(list)
        for X in (evens if U%2 else odds):
            if pair(U,X):
                other[(k(X)*X)%L].append(X)
        for a,Z in groups.items():
            for Y,W in combinations_with_replacement(Z,2):
                for X in other.get((eq-2*(k(Y)*Y+k(W)*W))%L,()):
                    if 2*k(Y,13)**2+2*k(W,13)**2+k(X,13)**2>limit:
                        continue
                    if 2*k(Y,13)*k(Y)+2*k(W,13)*k(W)+k(X,13)*k(X)!=target:
                        continue
                    if gcd(X,Y,W,U,390)!=1:
                        continue
                    if any(not pair(u,v) for u,v in combinations((X,U,Y,W),2)):
                        continue
                    if a<4 and max(code[X][0],code[U][0])>a+1:
                        continue
                    if a<4 and max(t[0] for t in row)>a:
                        continue
                    raise AssertionError((row,X,Y,W))


def verify():
    info,rows=quartets(13,1,36)
    places,rest=seven(13,1,36,rows)
    assert len(rest)==6
    two_pairs(places,rest)
    print("Mixed five, packets 7,13   six quartets, two pairs impossible")


if __name__=="__main__":
    verify()
