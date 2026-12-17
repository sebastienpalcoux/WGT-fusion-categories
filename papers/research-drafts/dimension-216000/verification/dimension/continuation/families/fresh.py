"""Upper bounds for adjoining a fresh odd prime to any exponent.

For each earlier divisor A we bound the prime x in a putative minimal
obstruction A*x^e with x odd, x not dividing A, e arbitrary and >=2.
Then take a maximum over square-full divisors. The calculation does
not enumerate later dimensions or upper-bound their exponents.
"""
import gzip,sys
from math import prod,isqrt
from functools import lru_cache
from collections import Counter
from swaprules import impossible
from rays import cost,choices,crossing,parse,ROOT,chart,cap,INF,gap

@lru_cache(None)
def prime(n):
    if n<2:return False
    if n%2==0:return n==2
    return all(n%d for d in range(3,isqrt(n)+1,2))

def R(H):
    return {p for p in range(5,12*H+2,2)if prime(p) and
        (p<=2*H or any((p-1)%i==0 and p-1<=i*H for i in (*range(1,11),12)))}

assert max(R(8))==97 and max(R(16))==193
def three(A):
    # The inputs are the two fixed primes. The extra prime is odd.
    F=dict(A)
    if min(F.values())<=4 or F.get(3,INF)==5 or F.get(7,INF)==5:return 0
    (p,a),(q,b)=A
    if p==2:
        if a<=6:return 0
        if a==7:
            if q not in (3,5) or b<12:return 0
            return 5
        if a<=9:return 7
    if F.get(5)==5:return 5
    if p!=2 and a==5:return q
    if p!=2 and b==5 and (q<2*p or q%4==3 and q*q<6*p*p):return q
    return INF

def direct(A,pos):
    # F contains precisely the fixed primes with their Delta exponents.
    G=dict(A)
    F=dict(A)
    if 2 not in F and pos:return 0
    if 2 in F:
        F[2]-=pos
        if F[2]<4:return 0
    a=F.get(2,0)
    k=1+len(A)
    history=INF
    if k==4 and tuple(F)[:2]==(2,3) and G[2]<=9 and G[3]<=4 and A[-1][1]<=4:
        # cloud:replacement 2 excludes every x outside the list.
        r=A[-1][0]
        X=R(2**(G[2]//2))
        history=max((p for p in X-{r} if not impossible(p,r)),default=0) if r in X else 0
    odds={p:e for p,e in F.items()if p>2}
    sq=[p for p,e in odds.items()if e==2]
    c=sum(e==3 for e in odds.values())
    if not sq:
        if k==5 and a==4 and not pos and c>=3:return 0
        if k==4 and c:
            # If x is squared use fam:square-cubes, otherwise the
            # four-prime cube argument and its size-independent parts.
            if c>=2 or a==4 or (a==5 and not pos):return 0
            if a and (4 in odds.values() or odds.get(3)==5):return 0
        return history
    if 3 in sq:return 0
    if not a:
        if any(t in (5,7,13,17) for t in sq):return 0
        if k==4 and 11 in sq:
            if len(sq)>1 or any(F.get(p,INF)<=e for p,e in ((3,9),(5,7),(7,5),(19,3))):return 0
    if k in (4,5) and c>=k-3:return 0

    if k==4 and a and a<=5:return 0
    for p in sq:
        if k==4 and a:
            if a<=9 and p!=3 and F.get(3,INF)<=7:return 0
            if a<=7 and p!=7 and F.get(7,INF)<=5:return 0
        # omit the fresh prime and the largest remaining fixed cap
        u=sorted(cap(t,e) for t,e in F.items() if t!=p)
        if 2*prod(u[:-1])<=p:return 0
        if not a:continue
        z=tuple(t for t in F if t!=p)
        for f,d in chart.get((p,z),()):
            if all(F[t]<=f[t]for t in z):
                bound=max((x for x,r in d.items() if r[pos] and x not in G),default=0)
                history=min(history,bound)
    return history

def tests(A):
    # Worst valuation at 2 is in the ordinary table.
    d=len(A)==2
    for p,e in A:
        if p!=2:
            C=prod(sorted(cap(r,h) for r,h in A if r!=p)[:-1])
            b=cost(p,e)
            z=max((a for a,g,v in choices(p,e,C,d)),default=0)
            yield z,p,e,C,d

def bound(A):
    if len(A)<2:return 0
    B=three(A) if len(A)==2 else max(direct(A,False),direct(A,True))
    M=prod(p**e for p,e in A)
    if 176400**2%M==0: B=min(B,379)
    if 216000**2%M==0: B=min(B,960)
    if len(A)==2 and A[0][0]==2:
        B=min(B,crossing(2**max(1,(A[0][1]-1)//2)))
    if B<3:return 0
    Q=sorted(tests(A))
    top=min(B,Q[0][0])
    for x in range(top-(top+1)%2,2,-2):
        if x in dict(A) or not prime(x):continue
        if not any(gap(x,t,e,C,d)for u,t,e,C,d in Q):
            return x
    return 0


def verify(write):
    if write:
        out=gzip.GzipFile('fresh.tsv.gz','wb',mtime=0)
        out.write(b'M\tmax_fresh_odd_prime\n')
    B={}
    tally=Counter()
    with gzip.open(ROOT/'ledger.tsv.gz','rt') as f:
        next(f)
        for i,line in enumerate(f,1):
            n,s,*_,u=line.split('\t')
            n=int(n)
            A=parse(s)
            b=bound(A)
            for p,e in A:
                b=max(b,B[n//(p if e>2 else p*p)])
            B[n]=b
            assert 0<=b<=1+int(u)
            if write:out.write(f'{n}\t{b}\n'.encode())
            tally[len(A),b==0]+=1
            if '--verbose'in sys.argv and i%50000==0:print(i,max(B.values()),file=sys.stderr,flush=True)
            if n in (176400**2,5*88200**2,12*54000**2,15*54000**2):
                print(n,s,'old',int(u)+1,'new',b,flush=True)
        assert i==len(B)==464062
    if write:out.close()
    print('By support with bounds zero, positive')
    for k in range(7):
        print(k,tally[k,True],tally[k,False])
    print('All',len(B),'unrestricted',sum(b==0 for b in B.values()),'largest bound',max(B.values()))
if __name__=='__main__':verify('--write' in sys.argv)
