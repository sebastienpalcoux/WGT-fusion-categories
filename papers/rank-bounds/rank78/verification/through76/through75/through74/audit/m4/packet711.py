"""Direct H7/H11 signed-triple test at sparse 5 through rank 74."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod

BASES=(2,3,5)
def modulus(n):
    H=[]
    for p in BASES:
        v=gcd(*(q**n-1 for q in BASES if q!=p))
        e=0
        while not v%p:
            v//=p
            e+=1
        H.append(e)
    L=prod(p**e for p,e in zip(BASES,H))*gcd(*(p**n-1 for p in BASES))
    assert n%2==L%77==0
    assert all(h>0 and pow(p,h+n,L)==pow(p,h,L) for p,h in zip(BASES,H))
    return L,tuple(H)

def supports():
    V=[s for s in range(1,15) if bin(s).count("1")>=2]
    for a,b,c in product(V,repeat=3):
        if b>=c or a&b&c or not(a&b and a&c and b&c):
            continue
        yield a,b,c

def exact(v,H):
    if all(e<h for e,h in zip(v,H)):
        return 11**v[-1]*prod(p**e for p,e in zip(BASES,v))
    return None

def compatible(row,H):
    for x,y in combinations(row,2):
        d=exact(tuple(map(min,x,y)),H)
        if d is None:continue
        limit=7
        if x[3]==y[3]==0:limit*=11
        if all(t[2]%2==0 or (t[2]<H[2] and t[2]<3) for t in (x,y)):
            limit*=5
        if 2*d<=limit:return False
    return True

def stage(n,prev=None):
    L,H=modulus(n)
    if prev is None:
        inputs=supports()
    else:
        old,rows=prev
        R,G=modulus(old)
        assert n%old==0 and L%R==0
        assert all(g<=h for g,h in zip(G,H))
        inputs=rows
    powers=[[pow(p,i,L) for i in range(n+h)] for p,h in zip(BASES,H)]

    @lru_cache(None)
    def terms(seed,scale):
        if prev is None:
            f=int(bool(seed&8))
            ranges=[range(1,n+h) if seed&(1<<i) else [0] for i,h in enumerate(H)]
        else:
            f=seed[-1]
            ranges=[[a] if a<g else range(a,n+h,old) for a,g,h in zip(seed,G,H)]
        out=defaultdict(list)
        for a,b,c in product(*ranges):
            v=11**f*powers[0][a]*powers[1][b]*powers[2][c]%L
            if scale*v%7==1:v=(-v)%L
            if scale*v%7!=6:continue

            out[v].append((a,b,c,f))
        return out
    survivors=set()
    for s in inputs:
        T=[terms(x,r) for x,r in zip(s,(2,1,1))]
        a,b,c=sorted(range(3),key=lambda i:len(T[i]))
        vals=[0]*3
        for x,y in product(T[a],T[b]):
            z=(1-x-y)%L
            if z not in T[c]:continue
            vals[a],vals[b],vals[c]=x,y,z
            for row in product(*(t[v] for t,v in zip(T,vals))):
                if compatible(row,H):
                    survivors.add(row)
    terms.cache_clear()
    return n,survivors


def centered(x,p):
    return (x+p//2)%p-p//2


def complete_11(T=-7749,N=5,start=(0,0)):
    if not N:
        if not T: yield ()
        return
    assert T and (T+N)%11==0
    for a,b,c in product(range(start[0],(T&-T).bit_length()),range(4),(0,1,3)):
        d=7*2**a*3**b*5**c
        if (a,d)<start:continue
        if 2*min(gcd(d,1000),gcd(d,3375))<=11:continue
        k=centered(-d,11)
        if k*k>N:continue
        for row in complete_11(T-k*d,N-k*k,(a,d)):
            yield (k,d),*row


def verify():
    prev=None
    counts=[]
    for n in (60,180,540,1080):
        prev=stage(n,prev)
        counts.append(len(prev[1]))
    assert counts==[136,13,7,4]
    print("Doubled seven and sparse five, signed triples",counts)
    assert prev[1]=={
        ((0,2,1081,0),(0,2,0,1),(0,0,1081,1)),
        ((3,3,0,1),(1,5,1081,0),(0,0,1081,1)),
        ((3,3,0,1),(3,0,3,0),(0,3,3,0)),
        ((4,0,1079,1),(2,4,1079,0),(0,2,0,1))}
    assert all((s*r-1)%625 for s,r in product((-1,1),(99,2376)))
    x,y,z=2376,1000,-3375
    assert x+y+z==1 and all(t%7==6 for t in [2*x,y,z])
    assert (x-1)%125==0 and (x-1)%625!=0
    assert y%125==z%125==0
    assert 2*gcd(x,y)<=21
    masks={(a,b,c) for a,b,c in product(range(3),range(2),range(2))
           if (a*x+2*b*y+2*c*z-2)%81==0}
    assert all(a>0 and b for a,b,c in masks)
    assert centered(-2*y,11)**2+centered(2*z,11)**2>18
    assert centered(-y,11)==1 and centered(z,11)==2
    assert 1-y+2*z==-7749
    rows=list(complete_11())
    assert len(rows)==4
    assert all(any(d in (6720,2520) for k,d in row) for row in rows)
    for c,d in product((2,3),(6720,2520)):
        assert centered(c*d,125)**2>=250*c
    print("Doubled seven and sparse five, actual triple",x,y,z,
          "completions at eleven",len(rows),"survivors 0")


if __name__=='__main__':
    verify()
