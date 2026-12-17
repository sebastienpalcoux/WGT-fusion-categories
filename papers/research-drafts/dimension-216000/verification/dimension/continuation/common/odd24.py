"""Exact homogeneous ternary test at a common degree 24 or 48."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import gcd

# All signs in r are the unique ones congruent to 1 modulo 3.
V = sorted((x for x in range(-19600, 19601)
            if x % 3 == 1 and abs(x) >= 4 and 19600 % x == 0), key=abs)

def forms():
    for u in V:
        yield 'L', (u,), (4,), (2,), -2*u
    for u, v in combinations_with_replacement(V, 2):
        if (2*u) % v == (2*v) % u == 0 and -u-v in V:
            yield 'D', (u,v), (2,2), (2,2), -u-v
    for t in V:
        options = tuple(x for x in V if t % x == 0)
        for n in (3, 4):
            for r in combinations_with_replacement(options, n):
                if sum(r) == (n-3)*t:
                    yield 'R'+str(n), r, (1,)*n, (-1,)*n, t
        for u in options:
            yield 'W', (u,u), (2,1), (2,-1), t
    for u in V:
        for v, w in combinations_with_replacement(V, 2):
            t = v+w-u
            if 2*(v+w) % u == (u-w) % (3*v) == (u-v) % (3*w) == 0 and t in V:
                yield 'F', (u,v,w), (2,1,1), (2,-1,-1), t

def rows():
    for shape, r, weight, f0, t in forms():
        assert all((x+y*t) % (3*x) == 0 for x,y in zip(r,f0))
        h = tuple(y*t//x for x,y in zip(r,f0))
        assert all(a%3 == 2 for a in h)
        if gcd(t,7)!=1:
            continue
        assert all(x%7 for x in r)
        word = tuple(sorted(a%7 for a,m in zip(h,weight) for _ in range(m)))
        for j,x in enumerate(r):
            yield ((h[j]%7,word), (shape,r,j,t,h))

def test():
    A = defaultdict(list)
    Y = defaultdict(list)
    for key,z in rows():
        shape, r, i, t, h = z
        if r[i] in (-8,16) and t%5:
            assert all(gcd(x,35)==1 for x in r)
            A[key].append(z)
        if r[i] in (-5,25):
            Y[key].append(z)
    checks=Counter()
    conclusions=defaultdict(set)
    for k, vals in A.items():
        for name, r, i, t, h in vals:
            x = r[i]
            checks[abs(x)*3, 'X']+=1
            for kind, b, j, ty, hy in Y[k]:
                checks[abs(x)*3, 'X,Y']+=1
                if h[i] % (hy[j]//(abs(hy[j]) & -abs(hy[j]))):
                    continue             # conservative: allow arbitrarily many twos
                if max(map(abs,h+hy))>abs(hy[j]):
                    continue
                checks[abs(x)*3, 'final']+=1
                assert h[i]==hy[j] and h[i] in (2,-4)
                assert max(map(abs,h))==abs(h[i])
                conclusions[abs(x)*3,h[i]].add((name,r,t,i))
    print('Tests on marked positions, allowing repeated orbit parameters')
    for k in (24,48):
        print(k,*(checks[k,step] for step in ('X','X,Y','final')))
        for H in (-4,2):
            print('h =', H, sorted(conclusions[k,H]))

if __name__=='__main__':
    test()

