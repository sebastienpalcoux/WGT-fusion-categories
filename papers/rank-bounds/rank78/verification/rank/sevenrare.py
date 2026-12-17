"""Four prime factors, a single packet of index one at seven."""
from collections import defaultdict
from itertools import product
from math import gcd

L = 16*27*5*gcd(2**36-1, 3**36-1, 5**36-1)


def centered(d):
    return (d+L//2) % L-L//2


def lists(p, q, count):
    # Signed odd and even degrees supported on q and seven,
    # with the additional factor of two for the even degrees.
    odd, even = defaultdict(set), defaultdict(set)
    for sign, b, a in product((-1,1), range(1,count+1), range(40)):
        d = sign*7*q**b*2**a
        if (d+1) % p == 0:
            (even if a else odd)[centered(d)].add((sign,b,a))
    return odd, even


def verify():
    A3,E3 = lists(3,5,36)
    A5,E5 = lists(5,3,38)
    A7,E7 = defaultdict(set), defaultdict(set)
    for sign, b, c, a in product((-1,1), range(1,39), range(1,37), range(40)):
        d = sign*3**b*5**c*2**a
        if (d+1) % 7 == 0:
            (E7 if a else A7)[centered(d)].add((sign,b,c,a))
    pairs = defaultdict(list)
    for b,f in product(A5,E5):
        pairs[(f-b) % L].append((b,f))
    rows = set()
    for a,e in product(A3,E3):
        for b,f in pairs.get((e-a) % L, ()):
            c = centered(-1-e-f)
            g = centered(-1-a-f)
            if c in A7 and c % 9 == 0 and g in E7:
                rows.add((a,e,b,f,c,g))
    assert rows == {(35,140,-21,84,-225,-120),
                    (35,-280,189,-126,405,90),
                    (-175,-280,-21,-126,405,300),
                    (875,560,-21,-336,-225,-540),
                    (-4375,350,-1701,3024,-3375,1350)}
    assert A5[-21] == {(-1,1,0)}
    assert A3[35] == {(1,1,0)} and E3[-280] == {(-1,1,3)}
    assert A5[189] == {(1,3,0)} and E5[-126] == {(-1,2,1)}
    assert E7[90] == {(1,2,1,1)}
    assert all(r[1] % 12 == 4 for r in A7[405])
    for degrees, odd, even in ((-4375,A3,E3), (-1701,A5,E5), (-3375,A7,E7)):
        assert all(t[0] == -1 for t in odd[degrees])
    assert all(t[0] == 1 for d, entries in ((350,E3), (3024,E5), (1350,E7))
               for t in entries[d])
    print("Four primes, packet seven   rare residues 5   trace and indicator survivors 0")


if __name__ == '__main__':
    verify()

