"""The five remaining positions in H7 when 5,7,13 have index one."""
from more import period
from pairs import exponent_pairs,centered
from itertools import combinations_with_replacement
from math import gcd

def k(x,p):
    return centered(-x,p)

def verify():
    L=period(36)
    assert L%(16*27*7*13)==0
    cross,odd,free=set(),set(),set()
    for i,u in exponent_pairs(36):
        x=5*2**i*3**u
        if (i and u and abs(k(x,7))==1 and k(x,13)==-k(x,7)
                    and gcd(x,4536)>=7):
            cross.add(k(x,7)*x%L)
        y=13*x
        if not i and u and abs(k(y,7))==1:
            odd.add(k(y,7)*y%L)
        if i and not u and abs(k(y,7))==1:
            free.add(k(y,7)*y%L)
    assert (len(cross),len(odd),len(free))==(45,13,13)
    rows=set()
    for triple in combinations_with_replacement(odd,3):
        for z in free:
            x=(-2105-sum(triple)-z)%L
            if x in cross:rows.add(tuple(centered(v,L) for v in (*triple,z,x)))
    assert rows=={(195,195,195,-260,-2430)}
    print("Single packets 5,7,13   triple of odd seven-positions",next(iter(rows)))

if __name__=="__main__":verify()
