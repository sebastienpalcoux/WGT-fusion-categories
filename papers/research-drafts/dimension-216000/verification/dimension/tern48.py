"""The extra checks at three when 48 is common and D_3 vanishes."""
from collections import Counter, defaultdict
from itertools import product, combinations, combinations_with_replacement
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent/'degree144'))
import neutral48

def subsets(S):
    for m in range(1,len(S)+1):
        yield from combinations(S,m)

def odd():
    seen = set()
    for label,r,f,a,t in neutral48.forms():
        if t%16:
            continue
        h = tuple(u*t//x%7 for x,u in zip(r,f))
        if any(abs(x) in (5,25) and y==2 for x,y in zip(r,h)):
            seen.add(tuple(sorted(y for y,b in zip(h,a) for _ in range(b))))
    print('odd words at 2 mod 7',sorted(seen))
    assert not seen.intersection({(2,2,6),(2,2,6,6)})

def forms():
    saved = neutral48.T
    try:
        neutral48.T = sorted((x for x in range(-19600,19601)
                              if x%3==1 and abs(x)>=4 and 19600%x==0),key=abs)
        for name,r,f,a,t in neutral48.forms():
            if t%16 or name=='D':
                continue
            e = 2 if name in ('W','F') else 1
            w = tuple(e*mass//(g*g) for g,mass in zip(f,a))
            b = tuple(g*m//e for g,m in zip(f,w))
            assert all(g*m==e*y for g,m,y in zip(f,w,b))
            yield name,r,f,w,b,t
    finally:
        neutral48.T = saved

def intersections():
    records = set()
    last = defaultdict(set)
    for name,r,f,w,b,t in forms():
        for I in subsets([i for i,x in enumerate(r) if x%8==4]):
            if sum(b[i]*r[i] for i in I)%16:
                continue
            for signs in product((1,-1),repeat=len(I)):
                if sum(z*b[i] for i,z in zip(I,signs)):
                    continue
                L = tuple(sorted(3*z*r[i]//4 for i,z in zip(I,signs)
                                 for _ in range(w[i])))
                if len({x%4 for x in L})==1:
                    records.add(L)
        if -5 not in r:
            continue
        for I in subsets([i for i,x in enumerate(r) if x%8 and gcd(x,35)>1]):
            if not any(r[i]==-5 for i in I):
                continue
            s = sum(b[i]*r[i] for i in I)
            if s%16:
                continue
            if any(s*y%(x&-x) for x,y in zip(r,f)):
                continue
            if any(s*f[i]%(2*(r[i]&-r[i])) for i in I):
                continue
            L = tuple(sorted(abs(r[i]) for i in I for _ in range(w[i])))
            last[name].add(L)
    print('degree fifteen', sorted((n,sorted(l)) for n,l in last.items()))
    print('signed intersections',len(records))
    assert all(all(x%7 for x in L) for V in last.values() for L in V)
    return records

def check(p,records):
    q = 35//p
    M = 315 if p==5 else 1575
    numbers = Counter()
    exceptional = Counter()
    for t in range(M,11026,M):
        if 11025%t:
            continue
        options = [x for x in range(-t,t+1) if abs(x)>1 and t%x==0
                   and (t//x+1)%4==0]
        for f in (4,6):
            for r in combinations_with_replacement(options,f):
                if sum(r)!=(4-f)*t:
                    continue
                if t%(p*p)==0 or sum(x for x in r if x%3)%9:
                    continue
                g = tuple(x for x in r if x%3==0 and x%9)
                assert len(g)<=4
                if g and g not in records and not any(
                    tuple(sorted(a+b))==g for a in records for b in records):
                    continue
                for A in subsets([i for i,x in enumerate(r) if abs(x)!=p]):
                    if not any(r[i]%(3*q) for i in A):
                        continue
                    S = sum(r[i] for i in A)
                    # At a member of A the ratio is 1-S/(4*r_i).
                    if any(S%(p*gcd(p,r[i])) for i in A):
                        continue
                    # The total sum (4-f)*t gives a common ratio too.
                    if len({(4-f)*t//gcd(p,r[i])*pow(r[i]//gcd(p,r[i]),-1,p)%p
                            for i in A})>1:
                        continue
                    if S%(3*q)==0:
                        numbers['fixed']+=1
                        continue
                    key = t,tuple(r[i] for i in A),tuple(x for i,x in enumerate(r) if i not in A)
                    if all(r[i]%p==0 for i in A):
                        numbers['high']+=1
                        assert key==(315,(-315,-315,-15,-15,-15),(45,))
                        continue
                    numbers['low']+=1
                    assert all(r[i]%p for i in A)
                    other = key[-1]
                    if f==6:
                        assert other[:2]==(-t,-t)
                        other = other[2:]
                    exceptional[t,key[1],other]+=1
    print('prime',p,sorted(numbers.items()))
    for row,n in sorted(exceptional.items()):
        assert n==2
        print(*row)

if __name__=='__main__':
    odd()
    records = intersections()
    for p in (5,7):
        check(p,records)

