"""Seven with three effective degrees, odd power at five and a packet at eleven."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod

BASES=(2,3,5)
@lru_cache(None)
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
    assert n%2==L%7==0
    assert n!=135000 or tuple(H)==(5,4,5)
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
        if 2*d<=limit:return False
    return True

def stage(j,n,prev=None):
    L,H=modulus(n)
    if prev is None:
        inputs=supports()
    else:
        old,rows=prev
        R,G=modulus(old)
        assert n%old==0 and L%R==0
        assert all(g<=h for g,h in zip(G,H))
        inputs=rows
    @lru_cache(None)
    def power(p,i):return pow(p,i,L)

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
            v=11**f*power(2,a)*power(3,b)*power(5,c)%L
            mod=4 if j==1 and scale==2 else scale
            if mod*v%7==1:v=(-v)%L
            if mod*v%7!=6:continue
            if j==1:v=v*scale%L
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
    power.cache_clear()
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


def check_trace(j,row,pidx):
    h=(5,4,5)[pidx]
    p=BASES[pidx]
    e=max([3 if p==5 else 2]+[r[pidx] for r in row])
    D=[11**r[-1]*prod(q**c for q,c in zip(BASES,r)) for r in row]
    terms=[d*centered(-j*d,7) for d in D]
    assert (j*terms[0]+terms[1]+terms[2]-j)%p**h==0
    outputs=set()
    for power in range(min(e,h),h+1):
        if p==5 and power<h and power%2==0:continue
        for mask in product(range(j+1),range(2),range(2)):
            selected=[i for i,m in enumerate(mask) if m]
            if any(power<h and row[i][pidx]>=power for i in selected):continue
            if (sum(u*v for u,v in zip(mask,terms))-j)%p**power:continue
            bad=False
            for i,l in combinations(selected,2):
                v=tuple(map(min,row[i],row[l]))
                g=exact(v,(5,4,5))
                if g and 2*g<=p*7*(11 if v[3]==row[i][3]==row[l][3]==0 else 1):bad=True
            if bad:continue
            outputs.add(power)
    return outputs

def valid(a,b,g,j):
    M=2**a*3**b*5**g*77
    return any((M//(2*5**g)+xi)%5**(g-1)==(j*M//7+xi)%7==(M//11+xi)%11==0
               for xi in (-1,1))

def verify():
    for j,counts in ((1,[408,29,16,9,9,7,7]),(2,[520,30,18,15,14,12,12])):
        prev=None
        for n,count in zip((36,180,540,1080,5400,27000,135000),counts):
            prev=stage(j,n,prev)
            assert len(prev[1])==count
        print('Seven',j,'effective triples',counts)
        left=[]
        for row in sorted(prev[-1]):
            T=[check_trace(j,row,i) for i in range(3)]
            if not all(T):continue
            assert T[1:]==[{3},{3}]
            left.append(row)
        assert left==[((j+1,3,0,1),(3,0,3,0),(0,3,3,0)),
                      ((j+1,3,0,1),(7,0,2,0),(0,1,2,1))]
        X=11*2**(j+1)*27
        assert centered(-j*X,7)*X==2376
        assert 2376+1000-3375==2376-3200+825==1
        assert all(not valid(a,3,3,j) for a in range(2,62))
        print('Accepted by trace',left,'mixed moment survivors 0')
    assert centered(-2000,11)**2+centered(-6750,11)**2>18
    assert centered(-1000,11)==1 and centered(-3375,11)==2
    rows=list(complete_11())
    assert len(rows)==4
    assert all(any(d in (6720,2520) for k,d in row) for row in rows)
    for c,d in product((2,3),(6720,2520)):
        assert centered(c*d,125)**2>=250*c
    print('Sparse-five completions',len(rows),'survivors 0')

if __name__=='__main__':verify()
