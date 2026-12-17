"""A supplementary restriction for the large dyadic branch at two fours."""
from math import prod
from collections import defaultdict
assert __debug__ and (3**119*5**7)**5 < 2**1100
record={}
for g in (3,5,7):
    w=5**g
    L=[]
    mod=7*w
    target={s*pow((7*(1+5**t)+w),-1,mod)%mod:1+5**t
            for t in range(0,g-2,2) for s in (-1,1)}
    assert len(target)==g-1
    G=defaultdict(list)
    x=2**16
    for a in range(17,1100):
        x*=2
        for j,c in target.items():
            G[j*pow(x,-1,mod)%mod].append((a,x,c))
    for b in range(9,1100):
        y=3**b
        for a,x,c in G[y%mod]:
            if min(a,b)>=120:continue
            if x*7**5>=(y*w)**5 or y*7**5>=(x*w)**5:continue
            if w*7**5>=(x*y)**5:continue
            assert any((s*7*c*x*y-1)%w==0 and (s*w*x*y-1)%7==0 for s in (-1,1))
            L.append((a,b,c))
    A=min(a for a,b,c in L)
    B=min(b for a,b,c in L)
    record[g]=len(L),A,B
    print('gamma',g,'count',len(L),'least alpha',A,'least beta',B)
    print('smallest M',min((7*x*y*w,a,b,c) for a,b,c in L for x,y in [(2**a,3**b)]))
assert record=={3:(219,51,9),5:(13,200,32),7:(1,350,75)}
