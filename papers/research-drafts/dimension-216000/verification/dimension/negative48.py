"""The tame neutral eigenspace when a prime is 5 or 7."""
from itertools import combinations_with_replacement
R = tuple(n for n in range(-19600,19601)
          if abs(n)>=4 and 19600%n==0 and n%3==1)
for p in (5,7):
    A = [n for n in R if n%p]
    c = [0,0]
    for t in A:
        candidates = [a for a in A if t%a==0]
        for r in combinations_with_replacement(candidates,4):
            if sum(r)!=t or any((x-r[0])%p for x in r):
                continue
            c[0] += 1
            assert len(set(r))==1
    for u in A:
        for v,w in combinations_with_replacement(A,2):
            if (u+2*v)%p or (v-w)%p:
                continue
            if (2*(v+w))%u or (u-w)%(3*v) or (u-v)%(3*w):
                continue
            if v+w-u not in R:
                continue
            c[1] += 1
            assert u==-2*v and v==w
    print(p, *c)
