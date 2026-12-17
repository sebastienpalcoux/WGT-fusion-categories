"""Verify all remaining degree patterns and the arithmetic in the last exclusions."""
from collections import Counter
from itertools import product

def hundred(a):
    # If u^0 is the low indicator and H is full at two, a block with degree
    # 100 meets its support only there, as explained in the proof.
    assert a.count(100) == 3
    assert all(x in (100,28,-980) for x in a if x%8 == 4)
    assert 3*100 % 8 != 0

def many():
    n = 0
    with open("many.cases") as f:
        for line in f:
            h,*a = map(int,line.split())
            assert h == -9800 and a[0] == 1 and len(a) == 9
            hundred(a)
            n += 1
    assert n == 620
    print("Seven or more low orbits, odd count of 100", n)

def few():
    counts = Counter()
    with open("lo.cases") as f:
        for line in f:
            r,c,w,p,*v = map(int,line.split())
            assert c == 1 and w == 0
            s,a = v[:2*r:2],v[1:2*r:2]
            t,h = v[2*r:2*r+2]
            U = v[2*r+2+r*r:]
            assert len(U) == r and a[p] == s[p] == 1
            full = tuple(sorted(x for x,q in zip(a,s) for i in range(q)))
            counts[t,h,full] += 1
            if h == -9800:
                assert t == 1 and all(x==2 for x in U)
                hundred(full)
                continue
            # U=2u. P_2 is a union of ternary orbits.
            terms = [(n,x,z) for n,x,z in zip(s,a,U) if x % 4 and x % 35 == 0]
            target = {-20:[], -1400:[(2,175,-1)] if 175 in a else [(1,-35,2)],
                      100:[(1,-35,2)]}
            assert terms == target[h]
            assert U[p] == (-4 if h == -20 else 2)
            for subset in product((0,1), repeat=len(terms)):
                b = U[p] + sum(n*x*z*j for (n,x,z),j in zip(terms,subset))
                assert b % (2*(abs(h)&-abs(h))) != 0
    assert sorted(counts.values()) == [8,30,33,36,78]
    for (t,h,a),count in sorted(counts.items()):
        print("Low degrees",*a,"orbit",t,"h",h,"count",count)
    print("Survivors",0)

if __name__ == "__main__":
    many()
    few()
