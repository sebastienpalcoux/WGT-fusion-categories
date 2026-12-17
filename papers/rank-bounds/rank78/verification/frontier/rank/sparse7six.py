"""Four- and eight-odd-position tests with packets five and thirteen."""
from itertools import product,combinations
from collections import defaultdict
from math import gcd
from pairs import shift_candidates,centered


def verify():
    n=36
    L=16*27*7*gcd(*(p**n-1 for p in (2,3,7)))
    assert L==138181680 and L%65==0
    assert all(pow(p,n+u,L)==pow(p,u,L) for p,u in ((2,4),(3,3),(7,1)))
    assert all(b%4==0
               for j,a,b,z,s in product((1,3),range(12),range(12),range(1,12,2),(-1,1))
               if (2**a*3**b*7**z*13+s)%5==0
               and (2**a*3**b*7**z*5*j+s)%13==0)

    def k(x,p):
        return centered(-x,p)

    def pair(x,y):
        g=gcd(x,y,L)
        if g%7==0:
            return True
        return g>1 and all(g>p for p in (5,13) if x%p and y%p)

    tags=defaultdict(set)
    O,A,E=set(),set(),set()
    for a,b,c,d in product(range(40),range(39),range(37),(1,5,13,65)):
        factors=[q for q in (2**a,3**b,7**c,5 if d%5==0 else 1,13 if d%13==0 else 1) if q>1]
        if len(factors)<2:
            continue
        x=2**a*3**b*7**c*d
        if any(x%p and (2*x<=p*max(factors) or k(x,p)**2>p-3) for p in (5,13)):
            continue
        for s in (-1,1):
            y=s*x%L
            tags[y].add((s,a,b,c,d))
            if not a:
                O.add(y)
            if b and c and d==65:
                continue
            if a:
                E.add(y)
            elif k(y,5)>=0:
                A.add(y)
    assert (len(O),len(A),len(E))==(4964,2539,33206)

    def signed(v):
        return tuple(centered(d,L)for d in v)

    parity={x:k(x,13)%2*2+k(x,5)%2 for x in A}
    possible=shift_candidates(A,E,L)
    four=set()
    for x in (v for v in A if v%5):
        for y in A:
            if (y%5 and y<x) or not pair(x,y):
                continue
            for z in possible(x,y):
                if z<y or (z%5 and z<x) or (parity[x]^parity[y]^parity[z])!=3:
                    continue
                q=-(1+x+y+z)//2
                for h in (q,q+L//2):
                    if (x+h)%L not in E or (y+h)%L not in E or (z+h)%L not in E:
                        continue
                    r=(x,y,z,(x+h)%L,(y+h)%L,(z+h)%L)
                    if any(not pair(u,v) for u,v in combinations(r,2)):
                        continue
                    if any(sum(k(d,p)**2 for d in r)>p-1 for p in (5,13)):
                        continue
                    if any(k(r[i],p)+k(r[3+(i+1)%3],p)+k(r[3+(i+2)%3],p)!=1
                           for p in (5,13) for i in range(3)):
                        continue
                    assert all({u[0] for u in tags[v]}=={1 if centered(v,L)>0 else -1} for v in r)
                    four.add(signed(r))
    assert four=={(-91,195,-2835,1274,1560,-1470),
                  (819,195,-105,364,-260,-560),
                  (-351,65,-105,-156,260,90)}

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
            if any(sum(k(d,p)**2 for d in r)>p-1 or sum(k(d,p)for d in r)!=1 for p in (5,13)):
                continue
            eight.add(signed(r))
    assert eight=={(195,-105,-91),(441,-351,-91),(455,-351,-105),
                   (3185,13562289,-13565475),(3185,-2835,-351)}
    required={195:(1,1,0,65),-105:(-1,1,1,5),-91:(-1,0,1,13),
              441:(1,2,2,1),-351:(-1,3,0,13),455:(1,0,1,65),
              3185:(1,0,2,65),13562289:(-1,27,0,13),
              -13565475:(-1,8,29,5),-2835:(-1,4,1,5)}
    for v,(s,b,c,d) in required.items():
        T={(s,0,b,c,d)}
        if v in (455,3185):
            T.add((s,0,b,c+18,d))
        assert tags[v%L]==T
    print("Packets five and thirteen, sparse seven, six fours   lists",len(O),len(A),len(E),
          "   four/eight",len(four),len(eight))


if __name__=="__main__":
    verify()
