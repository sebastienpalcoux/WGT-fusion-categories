"""Two patterns on four odd labels and a doubled seven."""
from collections import defaultdict
from itertools import product
from sevenrare import lists,L,centered
from double7 import terms


def verify():
    assert all((u**(b+36)-u**b)%L==0 for u,b in ((2,4),(3,3),(5,1)))
    A,E=lists(3,5,36)
    B,F=lists(5,3,38)
    X=terms(3,5,1)
    triples={(a,b,centered(-1-a-b)) for a,b in product(A,B)
             if centered(-1-a-b) in X}
    shifts=defaultdict(list)
    for b,f in product(B,F):
        shifts[(f-b)%L].append((b,f))
    rows=set()
    for a,e in product(A,E):
        for b,f in shifts.get((e-a)%L,()):
            x=centered(-1-e-f)
            if x in X:
                rows.add((a,b,x,e,f))
    assert len(triples)==5 and len(rows)==7
    targets={row[2] for row in triples|rows}
    for t in (1,2):
        Y=terms(2,3,t)
        Z=terms(2,5,3-t)
        assert all(centered(1-x-y) not in Z for x,y in product(targets,Y))
    print("Four primes, doubled seven   triples 5   two-pattern rows 7   survivors 0")


if __name__=='__main__':
    verify()
