"""Companion-pair tests for the four ordinary packets ending at thirteen."""
from itertools import combinations,combinations_with_replacement,product
from collections import defaultdict
from math import gcd
from fourjoint import k,allowed,L,budget,pair,C
from pairs import exponent_pairs

EXPECTED=((286,364,924,1001),(924,3276,6656,9009),(924,7371,16016,22464),
          (924,16016,19656,34749),(256256,729729,2985984,3459456))
CRT=((3,45),(15,21),(27,57),(39,33),(51,9))

def verify():
    V={}
    for (a,b),c in product(exponent_pairs(60),[u for u in range(1,1002) if 1001%u==0]):
        d=2**a*3**b*c%L
        if any(d in row for row in EXPECTED):
            assert d not in V
            V[d]=(a,b,c)
    assert len(V)==len(set().union(*EXPECTED))
    low=min(2**((u-a)%60)*3**((v-b)%60)*C//c
            for a,b,c in V.values() for u,v in CRT)
    assert low==495898225920
    T=[]
    for (a,b),c in product(exponent_pairs(60),(5,55,65,715)):
        d=2**a*3**b*c%L
        if not allowed(a,b,c) or abs(k(d,7))!=1:continue
        T.append((d,(d*k(d,7))%L,k(d,7)*k(d,11),k(d,7)*k(d,13),a,b,c))
    assert len(T)==2918
    code={x[0]:x[4:] for x in T}
    assert len(code)==len(T)
    code.update(V)
    W=32*27*gcd(2**360-1,3**360-1)
    assert W%L==0 and 32*(2**360-1)%W==0 and 27*(3**360-1)%W==0
    options={}
    def expanded(x):
        if x not in options:
            a,b,c=code[x]
            I=(a,) if a<4 else range(a,365,60 if b else 180)
            J=(b,) if b<3 else range(b,363,60)
            choices={k(x,7)*2**i*3**j*c%W for i,j in product(I,J)}
            assert all((r-k(x,7)*x)%L==0 for r in choices)
            options[x]=choices
        return options[x]
    stats=[]
    for V in EXPECTED:
        h,=[x for x in V if x%7]
        left=(1-h*k(h,7),-1-k(h,7)*k(h,11),-1-k(h,7)*k(h,13))
        assert left[0]%4
        D=[x for x in T if budget(V+(x[0],)) and all(pair(x[0],z) for z in V)]
        R=[x for x in D if x[4]>=4 and (x[4]+1)%60 in {u for u,v in CRT}
           and budget(V+(x[0],x[0]))]
        A=[x for x in D if x[4]<=1]
        matches=defaultdict(list)
        for y,x in product(R,A):
            if not pair(x[0],y[0]) or not budget(V+(y[0],y[0],x[0])):continue
            target=((left[0]-2*y[1]-x[1])%L,left[1]-2*y[2]-x[2],left[2]-2*y[3]-x[3])
            matches[target].append((y[0],x[0]))
        raw=0
        out=set()
        for z,w in combinations_with_replacement(D,2):
            key=((z[1]+w[1])%L,z[2]+w[2],z[3]+w[3])
            for y,x in matches.get(key,()):
                raw+=1
                S=(x,y,y,z[0],w[0])
                if not budget(V+S) or gcd(*S,h,L)!=1:continue
                if not all(pair(a,b) for a,b in combinations(S,2)):continue
                out.add((y,tuple(sorted([x,z[0],w[0]]))))
        lifts=[]
        for y,(x,z,w) in sorted(out):
            first=sorted([expanded(u) for u in (x,z,w,h)],key=len)
            H,B,E,F=first
            rhs={(1-e-f)%W for e,f in product(E,F)}
            if any((2*i+j+t)%W in rhs for i,j,t in product(expanded(y),H,B)):
                lifts.append((y,x,z,w,h))
        stats.append((len(D),len(R),len(A),raw,len(out),len(lifts)))
    assert stats==[(2648,151,78,0,0,0),(2864,128,42,43,41,0),
                    (2900,128,78,6,5,0),(2900,151,78,4,3,0),(2913,151,85,14,14,0)]
    print('Four ordinary packets, proper seven with a paired companion',stats)
if __name__=='__main__':verify()

