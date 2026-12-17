from itertools import product
from collections import defaultdict
from functools import cache
from math import gcd

BASE=(2,3,5)
SPEC={36:(4,3,1),180:(4,3,2),900:(4,3,3),4500:(4,3,4),
      13500:(4,4,4),40500:(4,5,4),121500:(4,6,4)}

@cache
def modulus(n):
    a,b,c=SPEC[n]
    W=2**a*3**b*5**c*gcd(*(p**n-1 for p in BASE))
    assert W%7==0
    assert all(pow(p,h+n,W)==pow(p,h,W) for p,h in zip(BASE,SPEC[n]))
    return W

def first(moving):
    W=modulus(36)
    def choices(idx,lo):
        Z=defaultdict(list)
        for s,i,j,k in product((-1,1),*[(0,) if not a else range(a,36+b)
                                         for a,b in zip(lo,SPEC[36])]):
            d=s*2**i*3**j*5**k%W
            if (d*(1+(moving==idx))+1)%7==0:
                Z[d].append((s,i,j,k))
        return Z
    X,Y,Z=[choices(i,lo) for i,lo in enumerate(((0,2,1),(2,0,1),(2,2,0)))]
    return {t for x,y in product(X,Y)
            for t in product(X[x],Y[y],Z.get((1-x-y)%W,()))}

def lift(old,m,n):
    L,W=modulus(m),modulus(n)
    assert W%L==0 and n%m==0
    def options(k,i):
        return (k,) if k<SPEC[m][i] else range(k,n+SPEC[n][i],m)
    @cache
    def entries(T):
        s,*exps=T
        out=defaultdict(list)
        for i,j,k in product(*(options(x,i) for i,x in enumerate(exps))):
            out[s*pow(2,i,W)*pow(3,j,W)*pow(5,k,W)%W].append((s,i,j,k))
        return out
    out=set()
    for a,b,c in old:
        X,Y,Z=map(entries,(a,b,c))
        for x,y in product(X,Y):
            for t in product(X[x],Y[y],Z.get((1-x-y)%W,())):
                out.add(t)
    return out

def verify():
    counts=[]
    for j in range(3):
        rows=first(j)
        tally=[len(rows)]
        for m,n in zip(SPEC,list(SPEC)[1:]):
            rows=lift(rows,m,n)
            tally.append(len(rows))
        counts.append(tally)
        if j:
            assert not rows
        else:
            assert rows=={
                ((-1,0,5,1),(1,3,0,3),(1,3,3,0)),
                ((-1,0,5,1),(1,n+3,0,3),(1,n+3,3,0)),
                ((-1,0,11,1),(1,3,0,3),(1,15,3,0))}
    assert counts==[[51,3,3,3,3,3,3],[24,0,0,0,0,0,0],[36,2,1,1,0,0,0]]
    v=26244
    assert gcd(v,n)==972
    L=3**9*gcd(2**v-1,3**v-1)
    assert pow(2,v,L)==1 and pow(3,v+9,L)==pow(3,9,L)
    assert [(i,j) for i in range(8,v+9,972) for j in range(15,v+15,972)
               if (5*pow(3,i,L)-37-pow(2,j,L))%L==0]==[(8,15)]
    print("Seven of index two, signed triples",counts)
    from itertools import combinations_with_replacement
    P=5**11
    for D in ((1215,1215,1000,216),(885735,885735,1000,884736)):
        for r in (2,3):
            for J in combinations_with_replacement(range(2,7),r):
                lo=sum(25**(6-i) for i in J if i<6)
                hi=lo+J.count(6)
                if 2*hi*min(D)<=P:
                    continue
                def distance(d):
                    t=(-lo*d)%P
                    return max(0,min(P-t,t-(hi-lo)*d))
                assert sum(distance(d)**2 for d in D)>6*P*hi//5-lo**2
    print("Five isolated beside double seven, digit sum at least 4")

if __name__=='__main__': verify()
