"""Independent chart check. No code imported from the profile or projection verifiers.
Read only the (p,N) arguments from the plain chart and compare after enumerating.
All sets of possible mixed and principal rows are recomputed by this program.
"""
from collections import Counter
from math import gcd, isqrt, prod, lcm
from itertools import combinations,product
from functools import lru_cache
from ast import literal_eval
from pathlib import Path
from hashlib import sha256

@lru_cache(None)
def fac(v):
    r={}
    x=2
    while x*x<=v:
        while v%x==0:
            v//=x
            r[x]=1+r.get(x,0)
        x=3 if x==2 else x+2
    if v>1:r[v]=1
    return r

@lru_cache(None)
def div(n):
    ds=[1]
    for p,a in fac(n).items():
        ds=[x*p**h for x in ds for h in range(a+1)]
    return sorted(ds)

def vp(n,p):return fac(n).get(p,0)
@lru_cache(None)
def low(n):
    return n//max(p**a for p,a in fac(n).items())

def enumerate_profiles(p,N,j):
    # Append a single orbit at a time. The next layer divides
    # the remaining signed sum, which is kept at full scale.
    coeff=[]
    for mult in sorted(set([1,j])):
        for h in range(1,1+isqrt((p-j)*mult//j)):
            for s in [-1,1]:
                k=s*j*h//mult
                coeff.append((s*h,k,mult,s*h*k))
    bases=[c for c in div(N) if 2*c>p]
    @lru_cache(None)
    def admissible(weight,cost):
        return tuple((d,h,k,m,w) for c in bases if 2*low(d:=c*weight)>p
                     for h,k,m,w in coeff if w<=cost and (k+j*d)%p==0)
    def gen(todo,cost,t,R,w,move):
        if cost==0:
            if not todo and not move and len(set(d for d,*_ in R))>=3:
                yield t,R
            return
        assert todo and todo%w==0
        weights=[(w,t)]
        if R:
            for q in ((t,) if t else (u for u in fac(abs(todo)) if p*N%u)):
                z=w*q
                while todo%z==0:
                    weights.append((z,q))
                    z*=q
        for z,q in weights:
            for d,h,k,m,x in admissible(z,cost):
                if m>1 and not move:continue
                nxt=move and m==1
                if not nxt and (cost-x)%j:continue
                if nxt and not any((cost-x-e*e)%j==0 for e in range(1,isqrt(cost-x)+1)):continue
                if R and z==w and (d,h,k,m)<R[-1]:continue
                if all(2*gcd(d,u)>p for u,*_ in R):
                    yield from gen(todo-d*h,cost-x,q,R+((d,h,k,m),),z,nxt)
    yield from gen(1,p-j,None,(),1,j>1)

def mults(R):
    C=Counter()
    for d,h,k,m in R:C[d]+=m
    return C

def masks(p,q,b,R,j,C,e,positive):
    # All subsets of orbit indices compatible at q. Return the pairs
    # charged by this choice. Every such pair must also pay for p.
    maxh=e//2-1-(e%2==0 and ((not positive and q==2) or (q!=2 and e>=6)))
    possible=[]
    for i,(d,h,k,m) in enumerate(R):
        a=vp(d,q)
        if a>maxh:continue
        if q>2 and 2*C[d]*low(d)<=q:continue
        if q>2*low(d) and not a and not any(k<=C[d] and k*low(d)>=q-1 for k in div(q-1)):continue
        pairs=frozenset((min(d,x),max(d,x)) for x in C if d!=x and a>=vp(x,q))
        if any(p*q>=limit(C,z) for z in pairs):continue
        possible.append((i,pairs))
    out=set()
    for k in range(1,len(possible)+1):
        for choice in combinations(possible,k):
            terms=[R[i] for i,_ in choice]
            if (sum(d*h for d,h,*_ in terms)-1)%(q**b):continue
            if e==4 and q>2:
                high=[(d,m) for d,h,k1,m in terms if d%q==0]
                if high and (len(set(d for d,m in high))>1 or (q-1)%sum(m for d,m in high)):continue
                if b==2 and sum(m*k1*k1*(q if d%q==0 else -1) for d,h,k1,m in terms)>j*j:continue
            pairs=frozenset().union(*(z for i,z in choice))
            if not pairs:return (pairs,)
            out.add(pairs)
    return tuple(z for z in out if not any(w<z for w in out))

def limit(C,z):
    x,y=z
    return 2*min(C[x],C[y])*gcd(x,y)

def test_joint(p,C,rules):
    if any(not a for a in rules.values()):return False
    for sets in product(*rules.values()):
        req={}
        for z,q in zip(sets,rules):
            for pair in z:
                req[pair]=req.get(pair,p)*q
        if all(u<limit(C,pair) for pair,u in req.items()):return True
    return False

def canmix(p,q,C,S):
    for ell in {s for d in C for s in fac(d)}:
        for v in range(1 if q==ell else 1+S[q]):
            for d,m in C.items():
                h=vp(d,q)
                L=d//ell**vp(d,ell)
                if q!=ell:L//=q**max(h-v,0)
                if L<=1 or 2*m*L<=p*(1 if h>v else q):break
            else:break
        else:return False
    return all(2*m*low(d)>p*(q if d%q else 1) for d,m in C.items())

def chart(p,N,trace=False):
    out={}
    raw=0
    nfac=fac(N)
    for j in div(p-1):
        if j>p-3:break
        for marker,R in enumerate_profiles(p,N,j):
            raw+=1
            C=mults(R)
            M=max(C)
            B0=lcm(*(d//gcd(d,h) for d,h,*_ in R))
            # No use of the preliminary test. At forced primes a failure for
            # the minimum modulus and a loose height bound is already enough.
            good=True
            for q,h in fac(B0).items():
                e=2*nfac[q]+1 if q in nfac else 2*max(vp(d,q) for d in C)+9
                if not masks(p,q,h,R,j,C,e,True):
                    good=False
                    break
            if not good:continue
            if marker:poss=[marker]
            elif N%2:poss=[2]
            else:poss=[t for t in range(3,max(2*m*low(d) for d,m in C.items()),2)
                       if p*N%t and fac(t)=={t:1}]
            for t in poss:
                if N*t%2:continue
                ss=list(nfac)+[t]
                S={q:max(vp(d,q) for d in C) for q in ss}
                mixed={q:canmix(p,q,C,S) for q in ss}
                floor=max(2*S[t],4 if t==2 else 2)
                cutoff=max(S[t]+2,3)
                while t**cutoff<=max(N,1+(p-j)*M):cutoff+=1
                for pos in (False,True):
                    if pos and any(d%2 and m*low(d)<=p for d,m in C.items()):continue
                    @lru_cache(None)
                    def inter(q,h,e):return masks(p,q,h,R,j,C,e,pos)
                    for a in range(vp(B0,t),cutoff+p-1):
                        if out.get((t,pos),10**9)<=max(floor,2*a):break
                        for c in div(N):
                            B=c*t**a
                            if B% B0 or B<=M or (j*B)%p not in (1,p-1):continue
                            opts=[]
                            for q in ss:
                                h=vp(B,q)
                                vals=[]
                                if (h>=S[q] and h>0 and (h>1 or
                                      (q>3 and (len(ss)>3 or q<2*p) and
                                       (set(ss+[p])!={2,3,5,7} or {q,p}!={5,7})))):
                                    vals.append(2*h)
                                if (q==2 and pos or
                                   (mixed[q] and 2*j*low(B)>p*(q if B%q else 1))):
                                    e=2*nfac[q]+1 if q!=t else 2*max(a,S[t],2)+3
                                    if e!=3 or (q>=5 and not h) or not any(
                                        d%q==0 and len(fac(d))<=2 for d in (*C,B)):
                                        vals.append(e)
                                if not vals:break
                                opts.append(vals)
                            if len(opts)!=len(ss):continue
                            for E in product(*opts):
                                rules={q:inter(q,h,e) for q,e in zip(ss,E) if (h:=vp(B,q))}
                                if test_joint(p,C,rules):
                                    lower=max(floor,2*a+int(E[-1]>2*a))
                                    out[t,pos]=min(out.get((t,pos),lower),lower)
                    inter.cache_clear()
    return raw,tuple((t,out.get((t,False),0),out.get((t,True),0)) for t in sorted({t for t,b in out}))

if __name__=='__main__':
    import sys
    if not __debug__:raise SystemExit('Enable assertions.')
    tablepath=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('manyrules.py')
    keys=literal_eval(tablepath.read_text().split('CHART = ',1)[1].split('def proof',1)[0].strip())
    H=sha256()
    total=n=0
    for p,N in sorted(keys):
        raw,result=chart(p,N)
        assert result==keys[p,N],(p,N,raw,result,keys[p,N])
        H.update(repr((p,N,raw,result)).encode()+b'\n')
        total+=raw
        n+=len(result)
        print(p,N,raw,result,flush=True)
    print('Verified',len(keys),'keys,',n,'triples,',total,'profiles')
    print('List digest',H.hexdigest())
