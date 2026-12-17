"""Odd triples at sparse five and single thirteen with doubled seven."""
from itertools import product,combinations
from math import gcd,prod
from functools import cache
from collections import defaultdict

P=(3,5,13)
@cache
def level(n):
    def v(p):
        r=1
        while all(pow(q,n,p**r)==1 for q in P if q!=p):r+=1
        return r-1
    H=tuple(map(v,P))
    L=gcd(*(p**n-1 for p in P))*prod(p**h for p,h in zip(P,H))
    assert all(pow(p,h+n,L)==pow(p,h,L) for p,h in zip(P,H))
    return H,L

def support():
    R=tuple(i for i in range(1,15) if i.bit_count()>=2)
    for t in combinations(R,3):
        a,b,c=t
        if a&b and a&c and b&c and not a&b&c:yield t

def centered(x,p):return (x+p//2)%p-p//2

def value(t,H):
    if any(v>=h for v,h in zip(t,H)):return None
    return abs(t[3])*prod(p**v for p,v in zip(P,t))

def valid(T,H):
    for x,y in combinations(T,2):
        g=value((*map(min,x[:3],y[:3]),gcd(x[3],y[3])),H)
        if g is None:continue
        g0=7 if abs(x[-1])==abs(y[-1])==1 else 1
        if x[2]==y[2]==0:g0=169
        if 2*g<=g0:return False
    return True

def stage(n,old=None,prev=None):
    H,L=level(n)
    if old:
        G,M=level(old)
        assert n%old==0 and L%M==0 and all(g<=h for g,h in zip(G,H))
        seeds=prev
    else:seeds=support()
    @cache
    def terms(t):
        if old:
            ranges=tuple((u,) if u<g else range(u,n+h,old) for u,g,h in zip(t,G,H))
            FF=(t[-1],)
        else:
            ranges=tuple(range(1,n+h) if (t>>i)&1 else (0,) for i,h in enumerate(H))
            FF=(7,-7) if t&8 else (1,-1)
        out=defaultdict(list)
        for a,b,c,f in product(*ranges,FF):
            d=pow(3,a,L)*pow(5,b,L)*pow(13,c,L)*f%L
            k=abs(centered(-2*d,7))
            if k>2:continue
            if c==0:
                if a<H[0] and 2*3**a*abs(f)<=169:continue
                if b<H[1] and 2*5**b*abs(f)<=169:continue
            out[d].append(((a,b,c,f),k))
        return out
    rows=set()
    for seed in seeds:
        tabs=[terms(z) for z in seed]
        i,j,k=sorted(range(3),key=lambda a:len(tabs[a]))
        for a,b in product(tabs[i],tabs[j]):
            z=(-1-a-b)%L
            if z not in tabs[k]:continue
            T=[None]*3
            for x,y,w in product(tabs[i][a],tabs[j][b],tabs[k][z]):
                V=x[1],y[1],w[1]
                if V.count(1)>1 or V.count(2)>2:continue
                T[i],T[j],T[k]=x[0],y[0],w[0]
                if valid(T,H):rows.add(tuple(T))
    terms.cache_clear()
    return rows

def verify():
    old=None
    rows=None
    for n,c in ((12,7668),(60,1345),(180,14),(540,5),(1620,10),(8100,1)):
        rows=stage(n,old,rows)
        old=n
        H,L=level(n)
        print(n,H,L,len(rows),flush=True)
        assert len(rows)==c
    T,=rows
    assert all(max(x[j] for x in T)>=e for j,e in ((1,25),(2,15)))
    print(T)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    verify()
