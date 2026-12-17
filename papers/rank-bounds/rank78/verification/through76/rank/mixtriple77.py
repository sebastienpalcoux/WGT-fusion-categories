"""Three effective terms at seven. Every lift and test uses integers."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm, prod

PERIODS = (36,180,540,1080,5400,27000,135000,270000,540000,
           1080000,2160000,4320000,12960000,38880000)
PAIRS = tuple(combinations(range(3),2))


def centered(x,p):
    return (x+p//2)%p-p//2


def prime(p):
    return p>1 and all(p%d for d in range(2,1+isqrt(p)))


def valuation(z,p):
    e=0
    while z%p==0:
        z//=p
        e+=1
    return e


@lru_cache(None)
def modulus(P,n):
    if n<=135000:
        H=tuple(valuation(gcd(*(q**n-1 for q in P if q!=p)),p) for p in P)
        L=prod(p**e for p,e in zip(P,H))*gcd(*(p**n-1 for p in P))
        # When a threshold is zero, still distinguish omission of the prime.
        H=tuple(max(1,h) for h in H)
    else:
        assert P==(2,3,5)
        a,b=valuation(n,2),valuation(n,3)
        assert n==2**a*3**b*5**4
        H=(a+2,b+1,5)
        candidates=(2**i*3**j*5**k+1
                    for i,j,k in product(range(a+1),range(b+1),range(5)))
        L=lcm(modulus(P,135000)[0],*(p**h for p,h in zip(P,H)),
              *(p for p in candidates if p>5 and prime(p)))
    assert L%7==0
    assert all(pow(p,h+n,L)==pow(p,h,L) for p,h in zip(P,H))
    return L,H


def supports(Q):
    V=[s for s in range(1,(1<<(3+len(Q)))-1) if bin(s).count("1")>=2]
    for a,b,c in product(V,repeat=3):
        if b<c and not(a&b&c) and a&b and a&c and b&c:
            yield a,b,c


def exact(P,v,H):
    if all(e<h for e,h in zip(v,H)):
        return v[3]*prod(p**e for p,e in zip(P,v))
    return None


def pair_test(P,Q,x,y,H,extra=1):
    g=exact(P,(*map(min,x[:3],y[:3]),gcd(x[3],y[3])),H)
    return g is None or 2*g>7*extra*prod(q for q in Q if x[3]%q and y[3]%q)


def compatible(P,Q,j,row,H,L):
    if P[-1]==17:
        assert j==1
        for p in Q:
            if L%p:
                continue
            t=0
            for r in row:
                d=r[3]*prod(pow(q,e,7*p) for q,e in zip(P,r))
                t+=centered(-d,7)*centered(-d,p)
            if t!=-1:
                return False
    return all(pair_test(P,Q,x,y,H) for x,y in combinations(row,2))


def stage(P,Q,j,n,prev):
    L,H=modulus(P,n)
    if prev is None:
        inputs=supports(Q)
    else:
        old,inputs=prev
        R,G=modulus(P,old)
        assert n%old==0 and L%R==0 and all(g<=h for g,h in zip(G,H))

    @lru_cache(None)
    def power(p,i):
        return pow(p,i,L)

    @lru_cache(None)
    def terms(seed,scale):
        if prev is None:
            f=prod(q for i,q in enumerate(Q) if seed&(8<<i))
            ranges=[range(1,n+h) if seed&(1<<i) else [0] for i,h in enumerate(H)]
        else:
            f=seed[-1]
            ranges=[[a] if a<g else range(a,n+h,old) for a,g,h in zip(seed,G,H)]
        out=defaultdict(list)
        for a,b,c in product(*ranges):
            d=f*power(2,a)*power(3,b)*power(P[2],c)%L
            if P[-1]==17 and any(L%p==0 and abs(centered(d,p))>bound
                                  for p,bound in ((5,1),(11,2))):
                continue
            k=centered(-j*d,7)
            if abs(k)!=(scale if j==1 else 3-scale):
                continue
            m=j if scale==2 else 1
            assert m*k%j==0
            out[(m*k//j)*d%L].append((a,b,c,f))
        return out

    survivors=set()
    for s in inputs:
        T=[terms(x,r) for x,r in zip(s,(2,1,1))]
        a,b,c=sorted(range(3),key=lambda i:len(T[i]))
        vals=[0]*3
        for x,y in product(T[a],T[b]):
            z=(1-x-y)%L
            if z not in T[c]:
                continue
            vals[a],vals[b],vals[c]=x,y,z
            for row in product(*(t[v] for t,v in zip(T,vals))):
                if compatible(P,Q,j,row,H,L):
                    survivors.add(row)
    terms.cache_clear()
    power.cache_clear()
    return n,survivors


def trace(P,Q,j,row,H,r):
    p,h=P[r],H[r]
    e=max([1 if p==5 else 2]+[v[r] for v in row])
    W=7*p**h
    D=[v[3]*prod(pow(q,c,W) for q,c in zip(P,v))%W for v in row]
    terms=[d*centered(-j*d,7) for d in D]
    assert (j*terms[0]+terms[1]+terms[2]-j)%p**h==0
    for t in range(min(e,h),h+1):
        for mask in product(range(j+1),range(2),range(2)):
            if (sum(u*v for u,v in zip(mask,terms))-j)%p**t:
                continue
            chosen=[row[i] for i,m in enumerate(mask) if m]
            if t<h and any(x[r]>=t for x in chosen):
                continue
            if all(pair_test(P,Q,x,y,H,p) for x,y in combinations(chosen,2)):
                return True
    return False


def moments(Q,j,D):
    mult=(j,1,1)
    H=[m*centered(-j*d,7)//j for m,d in zip(mult,D)]
    J=[m*d for m,d in zip(mult,D)]
    A=[h*d for h,d in zip(H,D)]
    assert sum(A)==1
    B=lcm(*(d//gcd(d,h) for d,h in zip(D,H)),prod(Q)*180)
    choices=[]
    for a,b in PAIRS:
        g=gcd(D[a],D[b])
        r=prod(p for p in Q if D[a]%p and D[b]%p)
        choices.append(range(r,(2*g-1)//7+1,r))
    for V in product(*choices):
        W=[[0]*3 for i in range(3)]
        for (a,b),v in zip(PAIRS,V):
            g=gcd(D[a],D[b])
            W[a][b]=J[a]//g*v
            W[b][a]=J[b]//g*v
        for a in range(3):
            z=-sum(c*t for c,t in zip(A,W[a]))
            if z%A[a] or not 0<7*(z//A[a])<2*J[a]:
                break
            W[a][a]=z//A[a]
        else:
            R=0
            for length in (2,3):
                for I in combinations_with_replacement(range(3),length):
                    d=prod(J[z] for z in I)
                    C=d-sum(c*prod(J[z]-7*W[z][i] for z in I)
                            for i,c in enumerate(A))
                    if C%(49*B) or not 0<=7*j*C<=49*d:
                        break
                    R=gcd(R,C//49)
                else:
                    yield length,B,R
                    continue
                break


def verify():
    survivors=[]
    for t,Q in [(5,(11,)),(5,(13,)),(5,(17,)),(5,(11,13)),(17,(5,11))]:
        P=(2,3,t)
        for j in ((1,2) if t==5 else (1,)):
            prev=None
            counts=[]
            for n in (PERIODS if t==5 else (36,180,360,720)):
                prev=stage(P,Q,j,n,prev)
                counts.append(len(prev[1]))
            H=modulus(P,n)[1]
            totals=[0,0,0]
            if t==17:
                assert not prev[1]
            for row in sorted(prev[1]):
                if not all(trace(P,Q,j,row,H,i) for i in range(3)):
                    continue
                D=tuple(exact(P,z,H) for z in row)
                assert None not in D
                totals[0]+=1
                for length,B,R in moments(Q,j,D):
                    totals[length-1]+=1
                    if length==3:
                        assert R==7*B and Q==(11,)
                        assert all((j*B-sign)%7 or (u*(7*B//11)-sign)%11
                                   for u in (1,2) for sign in (-1,1))
                        survivors.append((j,D,B))
            print("variable",t,"packets",Q,"j",j,"lifts",counts,"final",totals)
    print("before packet congruences",survivors)
    assert survivors==[(1,(1188,3200,825),950400),
                       (2,(2376,3200,825),950400),
                       (2,(4400,1728,2673),4276800)]
    print("survivors 0")


if __name__=="__main__":
    verify()
