"""Two paired companions in a seven-packet with six signs."""
from itertools import product
from math import gcd
from collections import defaultdict
from functools import cache

SPEC = {36:(4,3,1),180:(4,3,2),360:(5,3,2),1080:(5,4,2),3240:(5,5,2)}
BASE = (2,3,5)

def modulus(n):
    a,b,c = SPEC[n]
    W = 2**a*3**b*5**c*gcd(*(p**n-1 for p in BASE))
    assert W%7 == 0
    assert all(pow(p,h+n,W)==pow(p,h,W) for p,h in zip(BASE,SPEC[n]))
    return W

PROFILES = ((15,3,5),(5,3,15),(3,5,15),(5,3,3),(3,5,5),(3,3,5),(5,3,5))

def first():
    W = modulus(36)
    @cache
    def entries(d,U):
        X = range(2 if d==0 or U==3 else 1,39) if U%3==0 else (0,)
        Y = range(1,37) if U%5==0 else (0,)
        out = defaultdict(list)
        for s,i,j in product((-1,1),X,Y):
            v = s*2**d*3**i*5**j%W
            if (v+1)%7==0:
                out[v].append((s,d,i,j))
        return out
    A = entries(0,15)
    out = set()
    totals = []
    for D,P,Q in PROFILES:
        total = passed = 0
        for h in range(2,40):
            Y,Z = entries(h,P),entries(h,Q)
            values = range(1 if D==15 else 2,h+2 if h<4 else 40)
            for i in values:
                E = entries(i,D)
                for y,z in product(Y,Z):
                    u = (1-2*y-2*z)%W
                    if u%D:
                        continue
                    for e in E:
                        a = (u-e)%W
                        if a not in A:
                            continue
                        total += 1
                        keep = False
                        for r,t,j,k in product(A[a],E[e],Y[y],Z[z]):
                            if len({e,y,z})==3 and (r[0]!=-t[0] or j[0]!=-k[0]):
                                continue
                            out.add((r,t,j,k))
                            keep = True
                        passed += keep
        totals.append((total,passed))
    assert totals == [(532,180),(663,174),(565,138),(76,68),(80,16),(35,7),(39,10)]
    assert len(out)==7149
    return out

def lift(old,m,n):
    L,W = modulus(m),modulus(n)
    assert W%L==0 and n%m==0
    def choices(k,p):
        i = BASE.index(p)
        low,up = SPEC[m][i],SPEC[n][i]
        return (k,) if k<low else range(k,n+up,m)
    @cache
    def entries(T):
        s,d,x,y = T
        return [(s*pow(2,D,W)*pow(3,X,W)*pow(5,Y,W)%W,(s,D,X,Y))
                for D,X,Y in product(choices(d,2),choices(x,3),choices(y,5))]
    out = set()
    for A,E,Y,Z in old:
        pairs = defaultdict(list)
        for (y,j),(z,k) in product(entries(Y),entries(Z)):
            if j[1]==k[1]:
                pairs[(1-2*y-2*z)%W].append((j,k))
        for (a,r),(e,t) in product(entries(A),entries(E)):
            for j,k in pairs.get((a+e)%W,()):
                out.add((r,t,j,k))
    assert len(out)=={180:192,360:5,1080:2,3240:0}[n]
    return out

def verify():
    X = first()
    for m,n in zip(SPEC,list(SPEC)[1:]):
        X = lift(X,m,n)
    assert not X
    print("Seven signs, two pairs of companions   7149,192,5,2,0")

if __name__=='__main__':
    verify()

