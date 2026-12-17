"""Project a free final prime at an odd exact square and >=4 dimension primes.
The table is assumed even, so the final prime must be two if N is odd.
"""
from odd_square import *
from itertools import product


def low(d):
    return d//max(a for _,a in factors(d))


def multiplicities(terms):
    count=Counter()
    for d,h,k,m in terms:
        count[d]+=m
    return count


def height(q,e,pos):
    return (e-2)//2 - (e%2==0 and ((q==2 and not pos) or (q>2 and e>=6)))


def mixed_simple(q,p,j,B,count):
    for d,m in list(count.items())+[(B,j)]:
        if 2*m*low(d)<=p*(1 if d%q==0 else q):
            return False
    return True


def mixed(q,p,count):
    # Enlarge x at every prime except q and the omitted prime l.
    # All relevant q-valuation comparisons stay the same.
    for l in {r for d in count for r,_ in factors(d)}:
        for v in range(1 if l==q else 1+max(valuation(d,q) for d in count)):
            for d,m in count.items():
                u=valuation(d,q)
                g=d//(1 if q==l else l**valuation(d,l))//q**max(0,u-v)
                if g==1 or 2*m*g<=p*(q if v>=u else 1):
                    break
            else:
                break
        else:
            return False
    return True


def contact(q,H,m):
    return q<=2*H or any(k<=m and (q-1)//k<=H for k in divisors(q-1))


def intersections(pos,p,j,B,terms,e,count):
    n=len(terms)
    pairs=[]
    for a,b in combinations(range(n),2):
        d,f=terms[a][0],terms[b][0]
        if d==f:
            continue
        pairs.append((a,b,(2*min(count[d],count[f])*gcd(d,f)-1)//p))
    choices=[]
    for q,mod in factors(B):
        vmax=height(q,e[q],pos)
        powers=[valuation(d,q) for d,*_ in terms]
        candidates=[]
        for i,v in enumerate(powers):
            if v>vmax:continue
            d=terms[i][0]
            if q>2:
                if 2*count[d]*low(d)<=q:continue
                if not v and not contact(q,low(d),count[d]):continue
            if any(L<q and ((x==i and v>=powers[y]) or
                         (y==i and v>=powers[x])) for x,y,L in pairs):
                continue
            candidates.append(i)
        options=set()
        for length in range(1,len(candidates)+1):
            for rows in combinations(candidates,length):
                if (1-sum(terms[i][0]*terms[i][1] for i in rows))%mod:continue
                if q>2 and e[q]==4:
                    high=[i for i in rows if powers[i]]
                    if high and ((q-1)%sum(terms[i][3] for i in high)
                          or len({terms[i][0] for i in high})>1):continue
                    if mod==q*q and q*sum(terms[i][3]*terms[i][2]**2 for i in high) > (
                              j*j+sum(terms[i][3]*terms[i][2]**2 for i in rows if not powers[i])):
                        continue
                eligible=tuple(i for i,(x,y,L) in enumerate(pairs)
                         if (x in rows and powers[x]>=powers[y]) or
                            (y in rows and powers[y]>=powers[x]))
                options.add(eligible)
                if () in options:break
            if () in options:break
        if not options:return False
        if () not in options:choices.append((q,options))
    def extend(n,limits):
        if n==len(choices):return True
        q,options=choices[n]
        for eligible in options:
            if min(limits[i] for i in eligible)<q:continue
            nxt=limits.copy()
            for i in eligible:nxt[i]//=q
            if extend(n+1,nxt):return True
        return False
    return extend(0,[r for _,_,r in pairs])


def choices(N,pos,row,t):
    old,p,j,terms=row
    count=multiplicities(terms)
    if pos and any(d%2 and m*low(d)<=p for d,m in count.items()):
        return
    maxD=max(count)
    forced=lcm(*(d//gcd(h,d) for d,h,k,m in terms))
    cap={q:valuation(N,q) for q,_ in factors(N)}
    cap[t]=None
    canmix={q:mixed(q,p,count) for q in cap}
    assert 2 in cap
    floor={q:max(valuation(d,q) for d in count) for q in cap}
    a0=max(floor[t]+2,3)
    while t**a0<=max(N,1+(p-j)*maxD):
        a0+=1
    for a in range(valuation(forced,t),a0+p-1):
        for c in divisors(N):
            if c%(forced//t**valuation(forced,t)):continue
            B=c*t**a
            if B<=maxD or (j*B)%p not in (1,p-1):continue
            cases=[]
            for q in cap:
                b=valuation(B,q)
                full=2*b
                higher=2*(max(a,floor[q],2)+1 if q==t else cap[q])+1
                allowed=[]
                if b>=floor[q] and full>=(4 if q==2 else 2) and (full!=2 or q>=5):
                    if full==2 and set(cap)|{p}=={2,3,5,7} and {p,q}=={5,7}:
                        pass  # fam:dual
                    elif full!=2 or len(cap)!=3 or q<2*p:
                        allowed.append(full)
                if (q==2 and pos) or (canmix[q] and mixed_simple(q,p,j,B,count)):
                    if higher!=3 or (q>=5 and not b) or all(d%q or len(factors(d))>2 for d in [*count,B]):
                        allowed.append(higher)
                if not allowed:break
                cases.append(allowed)
            if len(cases)!=len(cap):continue
            for vals in product(*cases):
                exp=dict(zip(cap,vals))
                if intersections(pos,p,j,B,terms,exp,count):
                    yield B,exp


def freeprimes(N,row):
    t,p,j,terms=row
    if t is not None:
        if N%2==0 or t==2:
            yield t
        return
    if N%2:
        yield 2
        return
    count=multiplicities(terms)
    bound=max(2*m*low(d) for d,m in count.items())
    for t in primes_upto(bound-1):
        if p*N%t:
            yield t


def firsts(p,N):
    out={}
    raw=coarse=0
    for j in divisors(p-1):
        if j>p-3:continue
        for row in proper(N,p,j):
            check(row)
            raw+=1
            if not necessary_intersections(N,row):continue
            coarse+=1
            for t in freeprimes(N,row):
                for pos in (False,True):
                    base=max(4 if t==2 else 2,2*max(valuation(d,t) for d,*_ in row[-1]))
                    if out.get((t,pos),base+1)<=base:
                        continue
                    for B,E in choices(N,pos,row,t):
                        full=2*valuation(B,t)
                        lower=max(base,full)
                        if out.get((t,pos),lower+1)<=lower:
                            break
                        out[t,pos]=max(base,full+(E[t]>full))
                        # A non-full witness at this exponent of B may
                        # precede a full one at a different complementary part.
                        if out[t,pos]==lower:
                            break
    return raw,coarse,out

