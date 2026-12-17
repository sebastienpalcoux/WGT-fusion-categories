"""Rank-independent signed degree lists for a packet at seven."""
from collections import defaultdict
from itertools import product
from math import gcd
from sevenrare import L, centered, lists
from sevenrare import verify as rare


def odd():
    A3,_ = lists(3, 5, 36)
    A5,_ = lists(5, 3, 38)
    A7 = defaultdict(set)
    for sign, r, s in product((-1,1), range(2,39), range(1,37)):
        value = sign*3**r*5**s
        if (value+1) % 7 == 0:
            A7[centered(value)].add((sign,r,s))
    rows = []
    for a,b in product(A3, A5):
        c = centered(-1-a-b)
        if c in A7:
            rows.append((a,b,c))
    assert sorted(rows) == sorted([(-4375,-1701,6075),
                                  (-4375,13802859,-13798485),
                                  (-4375,15309,-10935),
                                  (55272665,-21,-55272645),
                                  (35,189,-225)])
    for a,b,c in rows:
        for (_,v,_), (_,u,_), (_,r,s) in product(A3[a], A5[b], A7[c]):
            if b == -21:
                assert u == 1 and r >= 2
            elif b == 189:
                assert (v,r,s) == (1,2,2)
                assert A3[a] == {(1,1,0)} and A5[b] == {(1,3,0)}
                assert A7[c] == {(-1,2,2)}
            else:
                assert v == 4 and s % 12 != 4 and u >= 5
    print("Four primes, packet seven   paired residues 5   high-power profiles 3")


def doubled():
    for h in (6075,-13798485,-10935):
        for t in (1,2):
            E = set()
            for sign,i,c in product((-1,1), range(2,40), range(1,37)):
                d = sign*2**i*5**c
                if ((3-t)*d+1) % 7 == 0:
                    E.add(centered(d))
            for sign,i,b in product((-1,1), range(2,40), range(2,39)):
                d = sign*2**i*3**b
                if (t*d+1) % 7 == 0:
                    assert centered(1-h-d) not in E
    print("Four primes, doubled seven   paired extensions 0")


def verify():
    rare()
    odd()
    doubled()


if __name__ == '__main__':
    verify()

