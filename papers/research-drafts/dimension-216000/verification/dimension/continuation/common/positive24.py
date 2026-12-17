"""Split R_3/R_4 test at a common degree 24.
Use the unmodified shapelist.py, rank8.py and rout1 of degree 36.
Run from that directory, or supply a copy in the directory status.
"""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import gcd
from pathlib import Path
import os
import sys

from odd24 import forms


def initial():
    all_lists = defaultdict(set)
    principal = defaultdict(set)
    for k, r, _, f, t in forms():
        if -8 not in r or t % 35:
            continue
        assert k in ('W','F','R3','R4')
        extra = k in ('R4','F')
        if extra:
            assert r[-1] == t
        key = (k,r[:-1] if extra else r)
        all_lists[key].add(t)

        widths = (1,2,2)[:len(r)] if k in ('W','F') else (1,)*len(r)

        def options(p, i):
            for a in product((0,1), repeat=len(r)):
                if not a[i] or any(c and x % p == 0 for c,x in zip(a,r)):
                    continue
                if sum(c*x*b*y for c,x,b,y in zip(a,r,widths,f)) % p == 0:
                    yield a

        for i,x in enumerate(r):
            if x != -8:
                continue
            for A,B in product(options(5,i),options(7,i)):
                if any(a and b and v != -8 for a,b,v in zip(A,B,r)):
                    continue
                principal[key + (A,B)].add(t)

    print('Signed lists at degree 24, with optional final t omitted')
    for key,T in sorted(all_lists.items()):
        print(*key, sorted(T))
    print('Marked lists with the two principal subsets')
    for key,T in sorted(principal.items()):
        print(*key, sorted(T))


def contacts():
    low = defaultdict(set)
    pair = Counter()
    for k,r,m,f,t in forms():
        if t % 35:
            continue
        for i,x in enumerate(r):
            if k not in ('R3','R4') or abs(x) % 16 != 8:
                continue
            for j,h in combinations([a for a in range(len(r)) if a!=i],2):
                y,z = r[j],r[h]
                if y % 4 == 0 or (y+z) % 16 != 8:
                    continue
                a = abs(x)//8
                low[a].add((y,z))
                assert gcd(y,z,35)>1
        for i,x in enumerate(r):
            if abs(x) not in (5,10,25,50):
                continue
            for j,y in enumerate(r):
                if abs(y) not in (7,14,49,98) or (x+y)%2:
                    continue
                # Equal magnitudes necessary for a fixed two-term vector.
                if abs(f[i]) == abs(f[j]):
                    pair[k,x,y] += 1
                    assert (x,y) == (10,-14)
    print('Low matched pairs, by dyadic multiplier')
    for a,vals in sorted(low.items()):
        print(a,sorted(vals))
    print('Potential two-term fixed vectors, with distinct prime supports')
    print(sorted(pair.items()))

def at_minimum_two():
    if not Path('rout1').exists():
        os.chdir(Path(__file__).resolve().parent / 'status')
    sys.path.insert(0,str(Path.cwd()))
    from shapelist import records
    count = Counter()
    for index,(k,n,r,B) in enumerate(records(False),1):
        for a,x in enumerate(r[:n]):
            if abs(x) != 15:
                continue
            for b,y in enumerate(r[:n]):
                if abs(y) != 21:
                    continue
                if k == 28 and max(a,b)>=4:
                    continue  # must be two fixed positions
                if B[a][a] != B[b][b]:
                    continue
                sign = B[a][a] - (1 if x*y>0 else -1)*B[a][b]
                if abs(sign) != 2:
                    continue
                count[k,sign] += 1
                assert sign==2 and k in (14,16,28,30)
                assert any(abs(v) in (3,9) for v in r[:n])
                if k in (28,30):
                    assert all(any(v%p for v in r[n:]) for p in (5,7))
                else:
                    assert r[n] % 35 == 0
                    def subsets(p,j):
                        for A in product((0,1),repeat=n):
                            if not A[j] or any(c and v%p==0 for c,v in zip(A,r)):
                                continue
                            if sum(c*v for c,v in zip(A,r)) % p == 0:
                                yield A
                    for A,C in product(subsets(5,b),subsets(7,a)):
                        assert any(u and v and abs(w) in (3,9)
                                   for u,v,w in zip(A,C,r))
    print('Dyadic minimum two, lists and ordered pairs by kind and difference')
    print(index, sorted(count.items()))


if __name__=='__main__':
    initial()
    contacts()
    at_minimum_two()

