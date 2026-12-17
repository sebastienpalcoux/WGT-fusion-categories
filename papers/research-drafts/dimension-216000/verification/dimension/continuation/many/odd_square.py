"""Necessary odd-square profiles for variable prime and unbounded exponent.
Work in ordinary or positive Delta. For a fixed N and two distinct primes
p (odd), t outside N, assume v_p(Delta)=2 and the degree cap away from
p,t divides N. Return necessary proper-orbit lists without a cutoff on
p, t, v_t, or B. A row with t=None has no t-divisible proper degree.
An empty list certifies the entire parameter range.
"""
from functools import lru_cache
from math import gcd, lcm, isqrt
from itertools import combinations
from collections import Counter
import sys

@lru_cache(maxsize=20000)
def factors(m):
    assert m>0
    a=[]
    q=2
    while q*q<=m:
        if m%q==0:
            b=1
            while m%q==0:
                b*=q
                m//=q
            a.append((q,b))
        q=3 if q==2 else q+2
    if m!=1: a.append((m,m))
    return tuple(a)

def divisors(N):
    out=[1]
    for q,m in factors(N):
        base=out.copy()
        while m!=1:
            out.extend(x*m for x in base)
            m//=q
    return sorted(out)

def center(x,p):
    return (x+p//2)%p-p//2

def primes_upto(bound):
    for x in range(2,bound+1):
        if factors(x)==((x,x),): yield x

def cost(term): return term[1]*term[2]

def degree_options(N,p):
    return [x for x in divisors(N) if 2*x>p]

def proper(N,p,j,trace=False):
    values=degree_options(N,p)
    if not values: return
    if trace:
        assert len(factors(N))==2
        cap=2*min(z for _,z in factors(N))*(p-3)
        # If t=2 the odd-prime trace argument is unnecessary.
        allowed=[q for q in primes_upto(cap-1) if p*N%q]
    # t=1, power=1 is the initial layer. Later, power=t**a.
    # 'carry' is 1 minus the signed degree sum at smaller exponents,
    # divided by power. A term is (d, h, k, orbit size).
    @lru_cache(maxsize=1000)
    def options(residue, minimum):
        candidates=[]
        for c in values:
            if any(2*(c//qpow)*minimum<=p for q,qpow in factors(c)):
                continue
            if minimum==1 and len(factors(c))<2: continue
            h=center(-c*residue,p)
            if h and j*h*h<=p-j:
                candidates.append((c,h,j*h,1))
            if j>1:
                k=center(-j*c*residue,p)
                if k and k*k<=p-j: candidates.append((c,k,k,j))
        return candidates

    def descend(t,power,carry,remaining,moving,chosen):
        avail=options(power%p,min(p,power))
        eligible=[]
        for c,h,k,m in avail:
            if h*k>remaining or (m>1 and moving): continue
            d=power*c
            if all(2*gcd(d,u)>p for u,*_ in chosen):
                eligible.append((c,(d,h,k,m)))
        def extend(start,amt,left,seen,terms):
            for i in range(start,len(eligible)):
                c,term=eligible[i]
                d,h,k,m=term
                budget=left-h*k
                if budget<0 or (m>1 and seen): continue
                if any(2*gcd(d,u)<=p for u,*_ in terms): continue
                newterms=terms+(term,)
                active=seen or m>1
                r=amt-h*c
                if budget==0:
                    if r!=0 or (j>1 and not active): continue
                    total=chosen+newterms
                    if len({u for u,*_ in total})<3: continue
                    yield (t,p,j,total)
                    continue
                assert r!=0
                if j>1 and active and budget%j: continue
                if j>1 and not active and not any((budget-v*v)%j==0
                     for v in range(1,isqrt(budget)+1)): continue
                yield from extend(i, r, budget, active, newterms)
                # End this layer. The next t-power ratio divides r.
                if t is None:
                    choices=((q for q in allowed if r%q==0) if trace else
                              (q for q,_ in factors(abs(r)) if p*N%q))
                else:
                    choices=(t,)
                for q in choices:
                    nextcarry=r
                    nextpower=power
                    while nextcarry%q==0:
                        nextpower*=q
                        nextcarry//=q
                        yield from descend(q,nextpower,nextcarry,budget,active,chosen+newterms)
        yield from extend(0,carry,remaining,moving,())
    yield from descend(None,1,1,p-j,False,())

def profiles(N,trace=False):
    H=max(x for q,x in factors(N))
    for p in primes_upto(2*(N//H)-1):
        if p<5 or N%p==0: continue
        for j in divisors(p-1):
            if j<=p-3:
                yield from proper(N,p,j,trace)

def check(profile):
    t,p,j,terms=profile
    assert sum(d*h for d,h,k,m in terms)==1
    assert sum(h*k for d,h,k,m in terms)==p-j
    assert all((k+j*d)%p==0 and m*k==j*h for d,h,k,m in terms)
    assert sum(m>1 for d,h,k,m in terms)==(j>1)
    assert len(set(d for d,*_ in terms))>=3
    assert all(2*gcd(d,e)>p for (d,*_), (e,*_) in combinations(terms,2))
    assert all(len(factors(d))>=2 for d,*_ in terms)

if __name__=='__main__':
    for N in map(int,sys.argv[1:]):
        C=Counter()
        for profile in profiles(N):
            check(profile)
            C[profile[:3]]+=1
        print(N,sum(C.values()),sorted(C.items(),key=str)[:10],flush=True)

def valuation(d,p):
    assert d
    a=0
    while d%p==0:
        d//=p
        a+=1
    return a

def necessary_intersections(N,profile):
    # all q whose occurrence in B is forced by d | hB
    t,p,j,terms=profile
    indices=list(range(len(terms)))
    mult=Counter()
    for d,h,k,m in terms: mult[d]+=m
    Bmin=lcm(*(d//gcd(h,d) for d,h,k,m in terms))
    pairs=[]
    for i,k in combinations(indices,2):
        d,e=terms[i][0],terms[k][0]
        if d!=e and min(mult[d],mult[e])==1:
            pairs.append((i,k,(2*gcd(d,e)-1)//p))
    choices=[]
    for q,qpow in factors(Bmin):
        powers=[valuation(d,q) for d,*_ in terms]
        candidates=[]
        for i in indices:
            if q!=t and powers[i]>=valuation(N,q): continue
            if any(limit<q and ((a==i and powers[i]>=powers[b]) or
                   (b==i and powers[i]>=powers[a])) for a,b,limit in pairs): continue
            candidates.append(i)
        possible=set()
        for mask in range(1,1<<len(candidates)):
            rows=[candidates[i] for i in range(len(candidates)) if mask>>i&1]
            if sum(terms[i][0]*terms[i][1] for i in rows)%qpow!=1: continue
            eligible=tuple(i for i,(a,b,_) in enumerate(pairs)
                    if (a in rows and powers[a]>=powers[b]) or (b in rows and powers[b]>=powers[a]))
            possible.add(eligible)
        if not possible: return False
        choices.append((q,possible))
    def extend(n,limits):
        if n==len(choices): return True
        q,options=choices[n]
        for eligible in options:
            if min((limits[i] for i in eligible),default=q)<q: continue
            nxt=limits.copy()
            for i in eligible: nxt[i]//=q
            if extend(n+1,nxt): return True
        return False
    return extend(0,[r for _,_,r in pairs])
