"""Project an unbounded t-primary direction in the exact-square exclusion.
No input bound on t or its exponent. Assumes exactly two prescribed
further primes, with exponents capped by 2v_q(N)+1. The code treats
both table types unless odd support forces ordinary.
"""
from odd_square import *
from itertools import product

def intersection_test(positive,p,j,B,terms,exponents):
    mult=Counter()
    for d,h,k,m in terms: mult[d]+=m
    pairs=[]
    for i,k in combinations(range(len(terms)),2):
        d,e=terms[i][0],terms[k][0]
        if d!=e and min(mult[d],mult[e])==1:
            pairs.append((i,k,(2*gcd(d,e)-1)//p))
    choices=[]
    for q,qpow in factors(B):
        e=exponents[q]
        upper=(e-2)//2
        if e%2==0 and ((q==2 and not positive) or (q>2 and e>=6)):
            upper-=1
        powers=[valuation(d,q) for d,*_ in terms]
        candidates=[]
        for i,a in enumerate(powers):
            if a>upper: continue
            d=terms[i][0]
            if q>2 and 2*mult[d]*(d//max(z for _,z in factors(d)))<=q: continue
            if any(limit<q and ((v==i and a>=powers[w]) or
                (w==i and a>=powers[v])) for v,w,limit in pairs): continue
            candidates.append(i)
        possible=set()
        for length in range(1,len(candidates)+1):
            for rows in combinations(candidates,length):
                if (1-sum(terms[i][0]*terms[i][1] for i in rows))%qpow: continue
                if q>2 and e==4:
                    high=[i for i in rows if powers[i]]
                    if high and ((q-1)%sum(terms[i][3] for i in high)
                           or len(set(terms[i][0] for i in high))>1): continue
                    if qpow==q*q and q*sum(terms[i][3]*terms[i][2]**2 for i in high) > (
                             j*j+sum(terms[i][3]*terms[i][2]**2 for i in rows if not powers[i])):
                        continue
                eligible=tuple(i for i,(a,b,_) in enumerate(pairs)
                         if (a in rows and powers[a]>=powers[b]) or
                            (b in rows and powers[b]>=powers[a]))
                possible.add(eligible)
                if () in possible: break
            if () in possible: break
        if not possible: return False
        if () not in possible: choices.append((q,possible))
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

def mixed_test(positive,p,j,B,terms,exponents):
    # Only the product bound for prime avoidance at fixed degrees.
    mult=Counter({B:j})
    for d,h,k,m in terms: mult[d]+=m
    for q,e in exponents.items():
        if (q==2 and positive) or 2*valuation(B,q)==e: continue
        for d,m in mult.items():
            if m!=1 or d%q==0: continue
            largest=max(a for _,a in factors(d))
            if 2*(d//largest)<=p*q: return False
    return True

def withstands(N,profile,positive,details=False):
    # Only four-prime Delta. The condition on H determines the tested p's.
    primes=[q for q,_ in factors(N)]
    assert len(primes)==2
    t,p,j,terms=profile
    assert t is not None   # otherwise all d divisible by both fixed primes
    primes.append(t)
    if 2 not in primes and positive: return False
    maxD=max(d for d,*_ in terms)
    forced=lcm(*(d//gcd(h,d) for d,h,k,m in terms))
    floor={q:max(valuation(d,q) for d,*_ in terms) for q in primes}
    # Beyond a0 every proper-subset difference has absolute value < t**a.
    # The full subset remains admissible only under the tests below.
    a0=0
    while t**a0<=max(N,1+(p-j)*maxD): a0+=1
    a0=max(a0,floor[t]+2,3)
    cap={q:valuation(N,q) for q in primes if q!=t}
    if 2 in cap and cap[2]<2: return False
    for c in divisors(N):
        if c%(forced//t**valuation(forced,t)): continue
        for a in range(valuation(forced,t),a0+p-1):
            B=c*t**a
            if B<=maxD or (j*B)%p not in (1,p-1): continue
            # The signed formula epsilon B k/d == 1 mod p follows
            # automatically. B>d and |k|>=1 exclude equality over Z.
            cases=[]
            for q in primes:
                b=valuation(B,q)
                upper=cap.get(q,max(a,floor[q],2)+1)
                full=2*b
                higher=2*upper+1
                choices=[]
                if b>=floor[q] and full>=(4 if q==2 else 2):
                    if full!=2 or (q>=5 and q<2*p): choices.append(full)
                # Among e>2b the largest odd cap relaxes every
                # height condition and has no fourth-power test.
                if higher>=4: choices.append(higher)
                # At k=4 an odd cube contradicts the required proper
                # pair containing that cube and another odd prime.
                cases.append(choices)
            for e in product(*cases):
                exp=dict(zip(primes,e))
                if not mixed_test(positive,p,j,B,terms,exp): continue
                if not intersection_test(positive,p,j,B,terms,exp): continue
                if details: print('projection witness',profile,B,exp)
                return True
    return False

def stats(N,survivors=None):
    out=Counter()
    for pr in profiles(N,True):
        check(pr)
        out['raw']+=1
        if not necessary_intersections(N,pr): continue
        out['coarse']+=1
        for positive in (False,True):
            if withstands(N,pr,positive):
                out['positive' if positive else 'ordinary']+=1
                if survivors is not None: survivors.append((positive,pr))
    return tuple(out[key] for key in ('raw','coarse','ordinary','positive'))

if __name__=='__main__':
    for N in map(int,sys.argv[1:]): print(N,*stats(N),flush=True)
