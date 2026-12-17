"""Infinite directions on all earlier fixed prime supports.

Read the validated ledger. Mark a subset of its prime columns as free.
Their valuations may take arbitrary nonnegative values simultaneously.
All unmarked valuations may range from zero through the original value.
This checks symbolic cylinders. No new dimension is scanned.
"""
import gzip
import sys
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,product
from math import prod, isqrt
from pathlib import Path
from manyrules import CHART
from raychart import EXTRA_CHART
CHART=CHART | EXTRA_CHART
from swaprules import impossible
from boxes import antichain
from raypairs import applies as raypair

if not __debug__:
    raise RuntimeError('Assertions are required.')
ROOT=Path(__file__).resolve().parent
INF=float('inf')
special={(2,a,b):antichain((2,a,b),(False,True)) for a,b in ((3,5),(3,7),(5,7))}
chart=defaultdict(list)
for (p,N),rows in CHART.items():
    # Tests only need the upper bounds on exponent halves and the support.
    t=N
    f={}
    i=2
    while i<=t:
        if t%i==0:
            e=0
            while t%i==0:
                t//=i
                e+=1
            f[i]=2*e+1
        i+=1
    assert t==1
    chart[p,tuple(f.keys())].append((f,{r[0]:r[1:]for r in rows}))

@lru_cache(None)
def divisors(n):
    return tuple(sorted(set(y for x in range(1,isqrt(n)+1) if n%x==0 for y in (x,n//x))))

def cap(p,e):
    return p**(e//2) if e!=INF else INF


def cost(t,e):
    # Lemma fam:phase-cost.
    if e%2:return 2*t**(e-1)-t**((e-1)//2)
    return ((t+1)//2)**2*t**(e-2)-int(e>=4)

def crossing(g,s=2):
    assert g>=2 and s>=2
    H=g*(g-1)//2
    a=(isqrt(4*H-3)+1)//2
    assert a*(a-1)<H<=a*(a+1)
    V=max(s*(2*H+1)//(s-1),3+2*H*(H-1)//a)
    if a>1:
        n=a*(a-1)
        V=max(V,3+2*n*(n-1)//(a-1))
    return V

def neutral(t,e,C,three):
    if e==2:return C*max(2,t-3)
    z=t**((e-1)//2) if e%2 else (t+1)//2*t**(e//2-1)
    if three:return t*((z*z-1)//(t*t)) if e>=5 else 0
    if (t,e)==(5,4):return 30*C
    L=12 if (t,e)==(3,4) else (z*z-1+(t-2)*z)//(t-1)
    return C*L

def choices(t,e,C,three):
    b=cost(t,e)
    for h in range(int(three),(e-2-int(three))//2+1):
        u=t**h
        v=b//(u*u)
        g=C*u
        yield min(crossing(g),1+g*v,1+neutral(t,e,C,three)),g,v

@lru_cache(None)
def gap(p,t,e,C,three):
    if C==INF or e==INF:return False
    for top,g,v in choices(t,e,C,three):
        if p>top:continue
        if p<=2*g or any(s<=g and (p-1)//s<=v for s in divisors(p-1)):
            return False
    return True

def tail(F):
    three=len(F)==3
    for t,e in F.items():
        if t==2 or e==INF:continue
        for p in F:
            if p==2 or p==t:continue
            if three:C=1
            else:C=prod(sorted(cap(r,b) for r,b in F.items()if r not in (p,t))[:-1])
            if gap(p,t,e,C,three):return True
    return False

def three(T):
    S=tuple(p for p,e in T)
    if S in special:
        if not any(all(e>=b for (p,e),b in zip(T,v)) for v in special[S]):return True
    F=dict(T)
    if min(F.values())<=4 or F.get(3,INF)<=5 or F.get(7,INF)<=5:return True
    (p,a),(q,b),(r,c)=T
    if p==2:
        if r>5 and F.get(5,INF)<=5:return True
        if a<=7 and r>5:return True
        if a<=9 and r>7:return True
    else:
        for x,y in ((p,q),(q,p)):
            if F[x]<=5 and (x in (5,7) or x<2*y or x%4==3 and x*x<6*y*y):
                return True
    return tail(F)


def small(F,pos,sq):
    if raypair(F):return "fam:raypairs"
    k=len(F)
    a=F.get(2,0)
    if 3 in sq:return 'red:cost'
    if a==0:
        if any(p in (5,7,13,17) for p in sq):return 'fam:odd-square'
        if 11 in sq and k==4:
            if len(sq)>1 or any(F.get(p,INF)<=b for p,b in ((3,9),(5,7),(7,5),(19,3))):
                return 'fam:odd-eleven'
    if k==4 and 0<a<=5:return 'fam:twounbounded'
    if F.get(5)==F.get(7)==2 and (tuple(F)==(2,3,5,7) or
        (tuple(F)==(2,3,5,7,11) and F[11]==3)):return 'fam:dual'
    if k in (4,5) and sum(h==3 for h in F.values())>=k-3:return 'fam:square-cubes'
    for p in sq:
        if k==4 and a:
            if p!=3 and a<=9 and F.get(3,INF)<=7:return 'fam:project'
            if p!=7 and a<=7 and F.get(7,INF)<=5:return 'fam:project'
        b=sorted(cap(r,e)for r,e in F.items()if r!=p)
        if 2*prod(b[:-2])<=p:return 'red:gcd'
        if not a:continue
        for t in F:
            if t==p:continue
            z=tuple(r for r in F if r not in (p,t))
            for f,d in chart.get((p,z),()):
                if all(F[r]<=f[r] for r in z):
                    lo=d.get(t,(0,0))[pos]
                    if not lo or F[t]<lo:return 'fam:multisquare'
    return None


def rest(F,pos):
    # In this routine an odd cap >=4 is for the whole interval [4,cap].
    k=len(F)
    a=F.get(2,0)
    odds={p:e for p,e in F.items()if p!=2}
    sq=[p for p,h in odds.items() if h==2]
    if sq:return small(F,pos,sq)
    c=sum(e==3 for e in odds.values())
    if k==5 and c>=3 and a==4 and not pos:return 'fam:four-of-eight'
    if k!=4:return None
    if c>=2:return 'red:no4cube.multiple'
    if not a:return None
    if c:
        if a==4 or a==5 and not pos:return 'red:no4cube.dyadic'
        if 4 in odds.values():return 'red:no4cube+new:paircondition'
        if odds.get(3)==5:return 'red:no4cube+prop:three-three-five'
        return None
    if (a==4 or (a==5 and not pos)) and tuple(F)[:2]==(2,3):
        q,t=tuple(F)[2:]
        b={(5,7):7,(5,11):5,(5,13):5,(7,11):5}.get((q,t),0)
        if F[3]<=b and F[q]<=5:return 'fam:rayfour'
    if a in (4,5):
        if 3 in F and max(odds.values())<=5:return 'fam:replace'
        if not pos and a==5 and 4 in odds.values():return 'red:no4five'
        # No bounded dimension cutoff is invoked.
    return None

# For every set of marked columns, the table not containing any marked
# prime was settled by the ledger. Every other supporting set is tested.
@lru_cache(100000)
def one(T,pos):
    F=dict(T)
    if 2 in F:
        if F[2]<4+pos:return True
        F[2]-=int(pos)
    elif pos:return True
    if tail(F):return True
    def parts(p,e):
        if p==2:return [e]+[b for b in (4,5) if b<e]
        return [e]+[b for b in (2,3) if b<e]


    for v in product(*(parts(p,e) for p,e in F.items())):
        if not band(tuple(zip(F,v)),pos):return False
    return True

@lru_cache(200000)
def band(B,pos):
    F=dict(B)
    return bool(rest(F,pos) or tail(F))

@lru_cache(500000)
def cert(T):
    if len(T)<=2 or not any(h==INF for p,h in T):return True
    if len(T)==3:return three(T)
    if len(T)==4 and T[0][0]==2 and T[1][0]==3:
        (_,a),(_,b),(p,c),(q,d)=T
        if a<=9 and b<=4 and min(c,d)<=4:
            if (c<=4 and impossible(q,p)) or (d<=4 and impossible(p,q)):return True
            H=2**(a//2)
            def outside(r):
                return r>2*H and all((r-1)%u or r-1>u*H for u in range(1,13) if u!=11)
            if outside(p) or outside(q):return True
    # Test smaller supports, then both obstruction types at this support.
    return (all(cert(T[:i]+T[i+1:]) for i in range(len(T)))
            and one(T,False) and one(T,True))

def expand(A,U):
    return tuple((p,INF if p in U else e) for p,e in A)
def maximal(A):
    S=tuple(p for p,e in A)
    best=[]
    # A proof for a larger subset applies to any smaller subset by restriction.
    for k in range(len(A),-1,-1):
        for U in combinations(S,k):
            if any(all(p in V for p in U) for V in best):continue
            if cert(expand(A,U)):best.append(U)
    return best

def parse(factors):
    if factors=="1":return ()
    return tuple(tuple(map(int,m.split('^')))for m in factors.split())
def display(V):
    return ' '.join(','.join(map(str,v))or '-' for v in V)


def verify(dump=False):
    coverage=Counter()
    if dump:
        dst=gzip.GzipFile('rays.tsv.gz','wb',mtime=0)
        dst.write(b'M\tprime_factors\tfree_prime_sets\n')
    with gzip.open(ROOT/'ledger.tsv.gz','rt') as src:
        next(src)
        for n,line in enumerate(src,1):
            M,labels,*_=line.split('\t')
            A=parse(labels)
            assert list(A)==sorted(A)
            V=maximal(A)
            coverage[len(A),len(V[0])]+=1
            if int(M) in (176400**2,5*88200**2,12*54000**2,15*54000**2):
                print(M,labels,display(V),flush=True)
            if dump:dst.write(('\t'.join([M,labels,display(V)])+'\n').encode())
            if n%25000==0 and '--verbose' in sys.argv:
                print(n,cert.cache_info(),file=sys.stderr,flush=True)
    if dump:dst.close()
    print('By support and maximum number of unrestricted primes')
    for k in range(7):
        print(k,*[coverage[k,h]for h in range(k+1)])
    print('Tested',n,'with a nonempty free direction',sum(v for (k,h),v in coverage.items()if h))
    assert n==464062
if __name__=='__main__':verify('--write'in sys.argv)

