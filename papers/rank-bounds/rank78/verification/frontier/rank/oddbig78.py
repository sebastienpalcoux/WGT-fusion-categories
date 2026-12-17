"""Odd nonunit triples on two arbitrary prime powers plus several packets."""
from functools import lru_cache
from math import prod
from itertools import product,combinations
from collections import defaultdict
from odd5q77 import calc, centered, prepare

def trial(bases,packets,nlist,verbose=False,six=False):
    P=bases+tuple(packets)
    H=()
    rows=prepare(bases,packets)
    old=0
    print(bases,packets,len(rows),end=' -> ',flush=True)
    prior=1
    for n in nlist:
        G,W=calc(bases,packets,n)
        assert W%prior==0 and (not old or n%old==0) and all(h<=g for h,g in zip(H,G))
        prior=W
        @lru_cache(None)
        def terms(r):
            z=defaultdict(list)
            ranges=[]
            for i,p in enumerate(bases):
                if not old:ranges.append([0] if not r[i] else range(1,n+G[i]))
                elif r[i]<H[i]:ranges.append([r[i]])
                else:ranges.append(range(r[i],n+G[i],old))
            ranges.extend([a] for a in r[len(bases):-1])
            signs=[r[-1]] if old else [-1,1]
            for ex in product(*ranges):
                d=prod(pow(p,a,W) for p,a in zip(P,ex))%W
                for sign in signs:
                    z[(-d*sign)%W].append(ex+(sign,))
            return z
        nxt=set()
        for r in rows:
            A=[terms(x) for x in r]
            ia,ib,ic=sorted(range(3),key=lambda i:len(A[i]))
            cols=[None]*3
            for x,y in product(A[ia],A[ib]):
                z=(1-x-y)%W
                if z not in A[ic]:continue
                cols[ia],cols[ib],cols[ic]=x,y,z
                good=True
                for p,j in packets.items():
                    if W%p or j!=1:continue
                    k=[centered(x,p) for x in cols]
                    if sum(c*c for c in k)>p-1 or max(c*c for c in k)>(1 if six and p==7 else p-3):
                        good=False;break
                if not good:continue
                for T in product(*(a[v] for a,v in zip(A,cols))):
                    for c,e in combinations(T,2):
                        common=tuple(map(min,c,e))
                        if any(v>=h for v,h in zip(common,G)):continue
                        g=prod(q**a for q,a in zip(P,common))
                        if any(not c[j] and not e[j] and 2*g<=p for j,p in enumerate(P) if p in packets and packets[p]==1):break
                    else:nxt.add(T)
        print(n,len(nxt),end=' ',flush=True)
        rows=nxt
        H=G
        old=n
        terms.cache_clear()
        if not rows:break
    print()
    return H,rows

A=(12,60,180,540,1620,4860)
B=(12,60,420,2940,20580,61740,185220,555660)
C=(12,60,120,240,720,2160,36720)
cases=(
 (11,{5:1,7:1},A,83,104,891),
 (7,{5:1,13:1},B,96,120,1911),
 (13,{5:1,7:1},(12,60,180,540,7020),120,120,351),
 (7,{5:1,17:1},B+(1666980,),30,120,5831),
 (17,{5:1,11:1},C,120,120,891),
 (7,{5:1,11:1,13:1},B,120,120,21021),
 (17,{5:1,7:1,11:1},C,120,120,2079),
 (11,{5:1,7:2,17:1},A+(14580,43740),120,120,37179),
)
def verify():
    for q,J,N,a,b,m in cases:
        six=q==17 and J=={5:1,7:1,11:1}
        H, rows=trial((3,q),J,N,six=six)
        P=(3,q)+tuple(J)
        maxima=[]
        for row in sorted(rows):
            exact=[prod(p**u for p,u in zip(P,z)) for z in row
                if not z[2] and all(t<h for t,h in zip(z,H))]
            if not exact:
                print("exception",row)
                assert six
                terms=[]
                for x,y,k,l,n,s in row:
                    assert x<H[0] and (not y or y>=36721)
                    terms.append((s*3**x*5**k*7**l*11**n,int(y>0)))
                assert sorted(terms)==[(-35,1),(-33,1),(1155,0)]
                assert 1+1155 < (35+33)*17**2
            else:
                maxima.append(min(exact))
        M=min(2**a*9,4*3**b)*q**3*prod(J)
        print('thresholds',H,'exact minimum at five',len(maxima),max(maxima))
        assert max(maxima)==m and m**4<25*M
if __name__=='__main__':verify()
