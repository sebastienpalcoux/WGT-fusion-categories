"""Seven with three effective degrees, odd power at five and a packet at Q."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod

BASES=(2,3,5)
@lru_cache(None)
def oldmodulus(n):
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
        return Q**v[-1]*prod(p**e for p,e in zip(BASES,v))
    return None

def compatible(row,H):
    for x,y in combinations(row,2):
        d=exact(tuple(map(min,x,y)),H)
        if d is None:continue
        limit=7
        if x[3]==y[3]==0:limit*=Q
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
            v=Q**f*power(2,a)*power(3,b)*power(5,c)%L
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


from math import lcm
Q=13
def isprime(p):
    return p>1 and all(p%d for d in range(2,1+int(p**.5)))

@lru_cache(None)
def modulus(n):
    if n<=135000:return oldmodulus(n)
    L,_=oldmodulus(135000)
    a=(n&-n).bit_length()-1
    b=0
    while n%3**(b+1)==0:b+=1
    h=(a+2,b+1,5)
    assert n==2**a*3**b*5**4
    ps=[2**i*3**j*5**k+1 for i,j,k in product(range(a+1),range(b+1),range(5))]
    L=lcm(L,2**h[0],3**h[1],5**h[2],*(p for p in ps if p>5 and isprime(p)))
    assert all(pow(p,m+n,L)==pow(p,m,L) for p,m in zip(BASES,h))
    return L,h

def trace(j,row,H,pidx,small=3,odd=True):
    h=H[pidx]
    p=BASES[pidx]
    e=max([small if p==5 else 2]+[r[pidx] for r in row])
    W=7*p**h
    D=[Q**r[-1]*prod(pow(q,c,W) for q,c in zip(BASES,r))%W for r in row]
    terms=[d*centered(-j*d,7) for d in D]
    assert (j*terms[0]+terms[1]+terms[2]-j)%p**h==0
    out=set()
    for t in range(min(e,h),h+1):
        if p==5 and odd and t<h and t%2==0:continue
        for mask in product(range(j+1),range(2),range(2)):
            chosen=[i for i,m in enumerate(mask) if m]
            if any(t<h and row[i][pidx]>=t for i in chosen):continue
            if (sum(u*v for u,v in zip(mask,terms))-j)%p**t:continue
            for i,l in combinations(chosen,2):
                g=exact(tuple(map(min,row[i],row[l])),H)
                if g and 2*g<=p*7*(Q if row[i][3]==row[l][3]==0 else 1):break
            else:out.add(t)
    return out

def lift(j):
    prev=None
    counts=[]
    for n in (36,180,540,1080,5400,27000,135000,270000,540000,1080000,2160000,4320000,12960000,38880000):
        prev=stage(j,n,prev)
        counts.append(len(prev[1]))
    H=modulus(n)[1]
    print('j7',j,'stages',counts,'thresholds',H)
    for row in sorted(prev[-1]):
        T=[trace(j,row,H,i) for i in range(3)]
        if all(T):yield tuple(exact(z,H) for z in row),T

from fractions import Fraction as F

def complete(j,rem=643,slots=None,moving=1,small=(0,0)):
    if slots is None:slots=4 if j==2 else 2
    if not slots:
        if not moving and not rem:yield ()
        return
    assert rem
    for a,b,c in product(range(small[0],(rem&-rem).bit_length()),range(3),(0,1,3)):
        d=2**a*3**b*5**c
        if (a,d)<small or d<=1:continue
        for u in range(moving+1):
            if not u and slots==moving:continue
            for s in (1,-1):
                if (7*d*(j if u else 1)+s)%13: continue
                for more in complete(j,rem-s*d,slots-1,moving-u,(a,d)):
                    yield ((s*d,u),)+more

def verify():
    for j in (1,2):
        rows=list(lift(j))
        expected=[((7488*j,64000,78975),[{9,10},{5,6},{3,5}])]
        if j==2:
            expected[:0]=[((325,300,624),[set(range(4,11)),set(range(2,7)),{3}]),((2250,624,1625),[{4,5},{2},{3}])]
        assert rows==expected
        print('Trace at 2,3,5',rows)
        gaps=[]
        assert 2*14976*4<5**9
        for a,b,c in product(range(5),repeat=3):
            if not 0<a+b+c<=4:continue
            lo=F(a,125)+F(b,3125)+F(c,78125)
            hi=lo+F(4-a-b-c,1953125)
            def distance(d):
                x=lo*d
                t=x.numerator//x.denominator
                return max(0,min(x-t,t+1-hi*d))
            loss=sum(distance(d)**2*(j if i==0 else 1) for i,d in enumerate(expected[-1][0]))-F(6,5)*hi+lo**2
            assert loss>0
            gaps.append(loss)
        print('Five interval count and minimum',len(gaps),min(gaps))
    assert centered(-2250,13)==-1
    assert 1+4500==7*643
    for j in (1,4):
        for a in range(4,16):
            M=2**a*9*125*91
            assert not any((2*M//7+s)%7==(j*M//13+s)%13==0 for s in (-1,1))
    for j in (2,3):
        D=list(complete(j))
        assert len(D)==(5 if j==2 else 0)
        assert all(any(2*gcd(2250,7*d)<=13 for d,u in row) for row in D)
        print('j13',j,'completions',len(D),'after gcd test 0')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    verify()
