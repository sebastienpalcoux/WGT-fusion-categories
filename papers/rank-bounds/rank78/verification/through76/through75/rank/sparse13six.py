"""Four- and eight-odd-position tests with sparse thirteen."""
from itertools import product,combinations
from collections import defaultdict
from math import gcd
from pairs import shift_candidates,centered


def verify():
    q,n=13,36
    def allowed(p):return p-1
    L=16*27*q*gcd(*(p**n-1 for p in (2,3,q)))
    assert L%35==0
    assert all(pow(p,n+u,L)==pow(p,u,L) for p,u in ((2,4),(3,3),(q,1)))
    def k(x,p):
        return centered(-x,p)

    def pair(x,y):
        g=gcd(x,y,L)
        if g%q==0:
            return True
        return g>1 and all(g>p for p in (5,7) if x%p and y%p)

    tags=defaultdict(set)
    O,A,E=set(),set(),set()
    for a,b,c,d in product(range(n+4),range(n+3),range(n+1),(1,5,7,35)):
        factors=[f for f in (2**a,3**b,q**c,5 if d%5==0 else 1,7 if d%7==0 else 1) if f>1]
        if len(factors)<2:
            continue
        x=2**a*3**b*q**c*d
        if a<4 and b<3 and c==0 and x<=105:continue
        if any(x%p and (2*x<=p*max(factors) or k(x,p)**2>min(p-3,allowed(p))) for p in (5,7)):
            continue
        for s in (-1,1):
            y=s*x%L
            tags[y].add((s,a,b,c,d))
            if not a:
                O.add(y)
            if b and c and d==35:
                continue
            if a:
                E.add(y)
            elif k(y,5)>=0:
                A.add(y)
    assert (len(O),len(A),len(E))==(7142,3236,25980)

    def signed(v):
        return tuple(centered(d,L)for d in v)

    parity={x:k(x,7)%2*2+k(x,5)%2 for x in A}
    possible=shift_candidates(A,E,L)
    four=set()
    for x in (v for v in A if v%5):
        for y in A:
            if (y%5 and y<x) or not pair(x,y):
                continue
            for z in possible(x,y):
                if z<y or (z%5 and z<x) or (parity[x]^parity[y]^parity[z])!=3:
                    continue
                off=-(1+x+y+z)//2
                for h in (off,off+L//2):
                    if (x+h)%L not in E or (y+h)%L not in E or (z+h)%L not in E:
                        continue
                    r=(x,y,z,(x+h)%L,(y+h)%L,(z+h)%L)
                    if any(not pair(u,v) for u,v in combinations(r,2)):
                        continue
                    if any(sum(k(d,p)**2 for d in r)>allowed(p) for p in (5,7)):
                        continue
                    if any(k(r[i],p)+k(r[3+(i+1)%3],p)+k(r[3+(i+2)%3],p)!=1
                           for p in (5,7) for i in range(3)):
                        continue

                    four.add(signed(r))
    assert four=={(41547519,76895,-76545,20773584,-20697040,-20850480)}
    sign={x:{u[0] for u in tags[x]} for x in O}
    assert all(len(v)==1 for v in sign.values())
    eight=set()
    for x in (v for v in O if v%5):
        for y in O:
            z=(-1-x-y)%L
            if z not in O or y>z:
                continue
            r=tuple(sorted((x,y,z)))
            if sum(next(iter(sign[v])) for v in r)!=-1:
                continue
            if any(not pair(u,v) for u,v in combinations(r,2)):
                continue
            if any(sum(k(d,p)**2 for d in r)>allowed(p) or sum(k(d,p)for d in r)!=1 for p in (5,7)):
                continue
            eight.add(signed(r))
    assert eight=={(76895,-76545,-351)}
    assert tags[76895]=={(1,0,0,3,35)}
    assert tags[-76545%L]=={(-1,0,7,0,35)}
    assert tags[-351%L]=={(-1,0,3,1,1)}
    for N in (108,468):
        D=16*27*13*gcd(*(p**N-1 for p in (2,3,13)))
        assert all(pow(p,N+u,D)==pow(p,u,D) for p,u in ((2,4),(3,3),(13,1)))
        I=range(N//36)
        z={-pow(3,3+36*a,D)*pow(13,1+36*b,D)%D for a,b in product(I,repeat=2)}
        hits=[]
        for i,l in product(I,repeat=2):
            x=35*pow(3,7+36*i,D)
            y=35*pow(13,3+36*l,D)
            if (x-y-1)%D in z:
                hits.append((i,l))
        assert hits==[(0,0)]
    print("Packets five and seven, sparse thirteen, six fours   lists",len(O),len(A),len(E),
          "   four/eight",len(four),len(eight))

if __name__=='__main__':
    verify()
