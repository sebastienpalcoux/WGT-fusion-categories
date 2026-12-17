from functools import lru_cache
from math import gcd,lcm,prod
from itertools import product,combinations
from collections import defaultdict
from sys import argv

from math import isqrt
def isprime(p):return p>1 and all(p%d for d in range(2,1+isqrt(p)))
def calc(bases,packets,n):
    H=[]
    W=1
    for p in [2]+list(bases):
        c=1
        while all(pow(q,n,p**c)==1 for q in bases if p!=q):c+=1
        W*=p**(c-1)
        if p!=2:H.append(max(1,c-1))
    W=lcm(W,*(i+1 for i in range(1,n+1) if n%i==0 and i+1 not in bases and isprime(i+1)))
    assert all(pow(q,h+n,W)==pow(q,h,W) for q,h in zip(bases,H))
    return tuple(H),W

def centered(x,p):return (x+p//2)%p-p//2

def prepare(bases,packets):
    P=bases+tuple(packets)
    supports=[i for i in range(1,2**len(P)) if i.bit_count()>=2]
    out=[]
    for a,b,c in combinations(supports,3):
        if a&b&c or not (a&b and b&c and a&c):continue
        out.append(tuple(tuple((s>>i)&1 for i in range(len(P)))+(0,) for s in (a,b,c)))
    return out

def trial(bases,packets,nlist,verbose=False):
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
                    if sum(c*c for c in k)>p-1 or max(c*c for c in k)>(1 if p==7 else p-3):
                        good=False;break
                if not good:continue
                for T in product(*(a[v] for a,v in zip(A,cols))):
                    for c,e in combinations(T,2):
                        common=tuple(map(min,c,e))
                        if any(v>=h for v,h in zip(common,G)):continue
                        g=prod(q**a for q,a in zip(P,common))
                        if any(not c[j] and not e[j] and 2*g<=p for j,p in enumerate(P) if p in packets):break
                    else:nxt.add(T)
        print(n,len(nxt),end=' ',flush=True)
        rows=nxt
        H=G
        old=n
        terms.cache_clear()
        if not rows:break
    print()
    assert H==(5,4)
    for row in sorted(rows):
        assert all(all(c<g for c,g in zip(r,H)) for r in row)
        D=tuple(prod(p**c for p,c in zip(P,r)) for r in row)
        assert 1+sum(d*r[-1] for d,r in zip(D,row))==0
        yield D

from fractions import Fraction as F

def verify():
    if not __debug__: raise RuntimeError("Enable assertions")
    periods=[12,60,120,240,720,2160,10800,54000,162000]
    for q,N in ((11,4),(13,3)):
        D=list(trial((3,5),{7:1,q:1},periods))
        assert len(D)==(2 if q==11 else 4)
        print("Exact degrees",D)
        A=[]
        for T in D:
            for a,b,c in product(range(N+1),repeat=3):
                if a+b+c>N:continue
                g=F(a,125)+F(b,3125)+F(c,78125)
                h=g+F(N-a-b-c,1953125)
                def dist(d):
                    k=(d*g).numerator//(d*g).denominator
                    return max(0,1-d*h,min(d*g-k,k+1-d*h))
                gap=sum(dist(d)**2 for d in T)-F(6,5)*h
                assert gap>0,(T,(a,b,c),gap)
                A.append(gap)
        print("Intervals",len(A),"smallest gap",min(A))

if __name__=="__main__":verify()
