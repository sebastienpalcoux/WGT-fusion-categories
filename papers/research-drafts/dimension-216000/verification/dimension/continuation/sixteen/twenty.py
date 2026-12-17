#!/usr/bin/env python3
"""Degree-20 witness. Exact auxiliary lists, no input. Python 3.9+."""
from itertools import combinations_with_replacement, product

def blocks():
    raw=[2**i*5**j for i in range(7) for j in range(4) if i+j and (i,j)!=(1,0)]
    D=[x if x%3==1 else -x for x in raw]
    # Rank nine, five neutral positions
    for u,v,w in product(D,repeat=3):
        if not {4,-8,16}.intersection((u,v,w)):
            continue
        if 2*(v+w)%u or (u-w)%(3*v) or (u-v)%(3*w):
            continue
        if not all(x%5 for x in (u,v,w)):
            assert u in (4,-8,16) and u in (v,w)
    print('Rank-nine check passed.')
    # Rank six, three or four neutral positions
    triples = set()
    for t,m in product((4,-8,16),(3,4)):
        L=[x for x in D if not x%5 or x*t>0]
        ans=set()
        for values in combinations_with_replacement(L,m-1):
            a=[t,*values]
            if all(x%5 for x in a):
                continue
            for c in D:
                if sum(a)!=(m-3)*c or any((x-c)%(3*x) for x in a):
                    continue
                b=a[:]
                if m==4:
                    b.remove(c)
                ans.add((tuple(sorted(b)),c))
        for b,c in sorted(ans):
            r=min(map(abs,b))
            assert sorted(map(abs,b))==[r,4*r,5*r]
            assert r in (4,8,16) and c%(4*r)==0 and c%5==0
            triples.add(b)
        print('Marked degree',9*abs(t),'neutral',m,'lists',len(ans))
    assert triples=={(-20,4,16),(-32,-8,40),(-80,16,64)}
    print('Signed triples',sorted(triples))

blocks()
