"""Replay for an odd prime p>5 of exponent two with Delta | (216000p)^2.

Uses the prior 108000 active-degree cap. Exact standard-library Python 3.10+.
The initial multiset recursion is adapted from twelve-active-degree.py.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product, permutations
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

CAP = 2**6 * 3**3 * 5**3
MAXIMUM = 2*3**3
assert CAP == 216000


@lru_cache(None)
def divisors(a):
    out = []
    for k in range(1, isqrt(a)+1):
        if a % k == 0:
            out.append(k)
            if k*k != a:
                out.append(a//k)
    return tuple(sorted(out))


def power(d, t):
    u = 1
    while d % t == 0:
        d //= t
        u *= t
    return u


@lru_cache(None)
def remainder(d):
    """Delete the largest primary part."""
    return min((d//power(d,t) for t in divisors(d) if len(divisors(t)) == 2),
               default=0)


def terms(p, j, B, m):
    """One proper orbit, of size m. Return degree, h, cost."""
    for H in range(1, isqrt((p-j)*m//j)+1):
        for d in divisors(H*B):
            if d >= B:
                break
            if CAP % d:
                continue
            for h in (-H, H):
                if (h+m*d) % p == 0 and 2*remainder(d) > p:
                    yield (d, h, j*h*h//m)


def append_fixed(p, prefix, pool, remaining, target):
    """Complete a list using a multiset of fixed orbits.

    The last constraint on target bounds the weighted average of h*d/cost.
    The gcd constraint applies to all degrees still available and the prefix.
    """
    if remaining == 0:
        if target == 0 and len({d for d,h in prefix}) >= 3:
            yield prefix
        return
    if not pool:
        return
    if gcd(*(d for d,h in prefix), *(d for d,h,w in pool)) != 1:
        return
    if target % gcd(*(h*d for d,h,w in pool)) != 0:
        return
    bounds = [remaining*h*d-target*w for d,h,w in pool]
    if min(bounds) > 0 or max(bounds) < 0:
        return
    for i,(d,h,w) in enumerate(pool):
        if w > remaining:
            continue
        # Repetition is allowed. Every individual d is already > p/2.
        tail = [z for z in pool[i:] if 2*gcd(z[0], d) > p]
        yield from append_fixed(p, prefix+((d,h),), tail,
                                remaining-w, target-h*d)


def profiles():
    for p in range(7, MAXIMUM):
        if len(divisors(p)) != 2:
            continue
        for B in divisors(CAP):
            if B % 64 or 2*B <= p:
                continue
            v = pow(B, -1, p)
            for j in (v, p-v):
                if j > p-3 or (p-1) % j:
                    continue
                fixed = sorted(terms(p, j, B, 1), reverse=True)
                if len(fixed) + int(j>1) < 3:
                    continue
                first = terms(p, j, B, j) if j > 1 else ((0,0,0),)
                for x,h,w in first:
                    prefix = ((x,h),) if j > 1 else ()
                    pool = [z for z in fixed if 2*gcd(x,z[0]) > p]
                    for orbits in append_fixed(p, prefix, pool, p-j-w, 1-x*h):
                        yield p, j, B, orbits


def subsets(p,j,B,o,t):
    """Masks for membership in P_t. Indices refer to p-inertia orbits."""
    sizes=[j]+[1]*(len(o)-1)
    multiplicity=Counter()
    for (d,h),n in zip(o,sizes):
        multiplicity[d]+=n
    limit={2:32,3:9,5:25}[t]
    u=power(B,t)
    full=(t!=2 and any(f%t and n==1 and 2*remainder(f)<=p*t
                      for f,n in multiplicity.items()))
    if full and any(power(d,t)>u for d,h in o):
        return
    if full:
        limit=min(limit,u)
    allowed=[]
    for i,(d,h) in enumerate(o):
        if power(d,t)>=limit:
            continue
        # If this position is principal at t, pair with each
        # proper label of t-height at most its own.
        if any(2*gcd(d,f)<=p*t and power(f,t)<=power(d,t)
               and (multiplicity[d]==1 or multiplicity[f]==1)
               for f in multiplicity):
            continue
        allowed.append(i)
    for n in range(len(allowed)+1):
        for I in combinations(allowed,n):
            if (sum(o[i][0]*o[i][1] for i in I)-1)%u==0:
                if full and u==t*t:
                    high=[i for i in I if o[i][0]%t==0]
                    if high and (len({o[i][0] for i in high})>1 or
                                 (t-1)%sum(sizes[i] for i in high)):
                        continue
                    def norm(J):
                        return sum(sizes[i]*(j*o[i][1]//sizes[i])**2 for i in J)
                    if t*norm(high)>j*j+norm(set(I)-set(high)):
                        continue
                yield tuple(sorted(o[i][0] for i in I))


def extra(d,a,f,b):
    """Product of additional eligible primes for two positions."""
    g=gcd(d,f)
    return prod(t for t in (2,3,5) if (a%t==0 and f//g%t)
                                     or (b%t==0 and d//g%t))


def signatures(p,o,choices):
    """One sorted tuple of masks for each degree."""
    counts=Counter(d for d,h in o)
    def ok(W):
        n=Counter((d,a) for d,L in W.items() for a in L)
        for (d,a),(f,b) in combinations(n,2):
            g=gcd(d,f)
            r=extra(d,a,f,b)
            if 2*g<=p*r and (n[d,a]==1 or n[f,b]==1 or g<p or g<=r):
                return False
        return True
    for sub in product(*choices):
        lists=[]
        for d,n in counts.items():
            col=tuple(I.count(d) for I in sub)
            options=[]
            for row in combinations_with_replacement(divisors(30),n):
                if col==tuple(sum(a%t==0 for a in row) for t in (2,3,5)):
                    options.append(row)
            lists.append(options)
        for rows in product(*lists):
            W=dict(zip(counts,rows))
            if ok(W):
                yield W


def survivors():
    total=Counter()
    for p,j,B,o in profiles():
        total[p,0]+=1
        choices=[sorted(set(subsets(p,j,B,o,t))) for t in (2,3,5)]
        if not all(choices):
            continue
        total[p,1]+=1
        assert (p,j,B) in ((7,1,216000),(13,1,43200))
        assert len(dict(o))==len(set(o))
        W=list(signatures(p,o,choices))
        if not W:
            continue
        total[p,2]+=1
        total[p,3]+=len(W)
        yield p,B,o,W
    print('p  profiles  subsets  profiles with signatures  signatures')
    for p in sorted({p for p,i in total}):
        print(p,*(total[p,t] for t in range(4)))

def singleton(p,B,o,W,d,isolated,Y=None):
    """Try the two signed moments for a single rational row of degree d."""
    assert len(W[d])==1 and d*d<(p-1)*B
    a=W[d][0]
    k=dict(o)
    active=(d+k[d])//p
    cells=[]
    for f,masks in W.items():
        g=gcd(d,f)
        for i,b in enumerate(masks):
            r=extra(d,a,f,b)
            C=[(d//g)*t*r for t in range(1,(2*g-1)//(p*r)+1)]
            if isolated and d*f//g==B:
                C=[v for v in C if p*v==d-k[d]*k[f]*(B//f)]
            cells.append((k[f]*f,C,0 if Y is None else Y[f][i]))
    A=[]
    H=[]
    for row in sorted(cells,key=lambda c:-len(c[1])):
        left=prod(len(L) for w,L,y in A)
        right=prod(len(L) for w,L,y in H)
        (A if left<=right else H).append(row)

    def partial(R):
        for L in product(*(C for w,C,y in R)):
            yield tuple(sum(w*q for (w,C,y),q in zip(R,line)) for line in
                        (L,tuple(a*a for a in L),
                         tuple(a*y for a,(w,C,y) in zip(L,R))))
    # The last coordinate is the cross moment with degree 1728.
    # Its value is zero for d=90 since 1728*90 < (p-1)*B.
    A0=set(partial(A))
    for t,q,c in partial(H):
        for z in ([0] if isolated else range(-5,6)):
            if (B*z-t,B*z*(2*active+z)-q,B*z*133-c) in A0:
                return True
    return False


P=13
B13=43200
YDIM=1728


def dot(k,V,W):
    return sum(k[f]*f*sum(x*y for x,y in zip(V[f],W[f])) for f in k)


def block_1728(o,I,m):
    """The row of one rational 1728, or the sum of a conjugate pair.

    Rows are stored in a dictionary indexed by degree. Equal-degree
    positions in I precede positions outside I. Sort within each part.
    """
    d=YDIM
    p=P
    B=B13
    k=dict(o)
    counts=Counter(f for f,h in o)
    assert counts[d]==I.count(d)==2
    high=[f for f in k if f!=d]
    known={}
    varied={}
    for f in high:
        n=I.count(f)
        assert n<=3
        v=m*(d-k[f]*(B//f))//p
        assert B%f==0 and p*v==m*(d-k[f]*(B//f))
        known[f]=(v,)*(counts[f]-n)
        g=gcd(d,f)
        C=range(5*d//g,(2*m*d-1)//p+1,5*d//g)
        varied[f]=tuple(combinations_with_replacement(C,n))

    for options in product(*(varied[f] for f in high)):
        V={f:W+known[f] for f,W in zip(high,options)}
        rem=-sum(k[f]*f*sum(W) for f,W in V.items())
        if rem%d:
            continue
        s=rem//d
        if s%5 or s<=0 or s*p>=4*m*d:
            continue
        for x in range(5,s//2+1,5):
            if (s-x)*p>=2*m*d or (m==2 and 2*x!=s):
                continue
            V[d]=(x,s-x)
            q=-dot(k,V,V)
            if q%B or not 0<=q<=5*m*m*B:
                continue
            # Multiplication by the nonnegative object in the proof.
            M=m*133*p-sum(k[f]**2*sum(W) for f,W in V.items())
            if M%p or M<m*p:
                continue
            yield V.copy(),q//B


def rational_1728(o,I):
    """Use both individual rows. Permute all equal-degree I positions
    in the second relative to the first, and respect symmetry at 1728."""
    k=dict(o)
    d=YDIM
    S=list(block_1728(o,I,1))
    for A,u in S:
        for C,v in S:
            for x in set(A[d])&set(C[d]):
                U={**A,d:(sum(A[d])-x,x)}
                W={**C,d:(x,sum(C[d])-x)}
                movable=[f for f in k if f!=d and I.count(f)>1]
                for choices in product(*(set(permutations(C[f][:I.count(f)]))
                                         for f in movable)):
                    for f,z in zip(movable,choices):
                        W[f]=z+C[f][len(z):]
                    n=-dot(k,U,W)
                    if n%B13==0 and 0<=n<=5*B13:
                        yield U,W.copy(),u,v,n//B13


def irrational_1728(o,I):
    """If a quadratic entry occurs, the two conjugate rows have a
    nonzero difference. Test all possible squares of its coefficients."""
    k=dict(o)
    d=YDIM
    p=P
    B=B13
    for V,q in block_1728(o,I,2):
        if q%2:
            continue
        choices=[]
        for f,row in V.items():
            step=d//gcd(f,d)
            for u,n in Counter(row[:I.count(f)]).items():
                # Each group has at most one pair of opposite nonzero h.
                assert n<=3
                L=[]
                if u%(10*step)==0:
                    L.append(0)
                if n>=2 and (n==2 or u%(10*step)==0):
                    for h in range(step,u,step):
                        if (h//step-u//step)%2:
                            continue
                        if (5*h*h<u*u and
                            5*h*h*p*p<(4*d-p*u)**2):
                            L.append(-5*f*k[f]*h*h)
                choices.append(L)
        for vals in product(*choices):
            if not any(vals):
                continue
            diff=sum(vals)
            if diff%B:
                continue
            a=q//2+diff//B
            b=q//2-diff//B
            if not a%2 and 0<=a<=10 and 0<=b<=10:
                return True
    return False


def pair_480(k,Y):
    """The sum of the two labels of degree 480. Each of their products
    has degree too small to meet all active phases. Use the linear and
    quadratic identities to solve for the final two entries."""
    expected={1728:1,1600:-1,1080:-1,675:1,480:1}
    assert k==expected
    B=B13
    comb=combinations_with_replacement
    for Z,H,D in product(comb(range(9,148,9),2),
                         comb(range(8,148,8),2),comb((64,128),3)):
        W={1728:(70,70),1600:Z,1080:(80,*H),675:D}
        t=sum(k[f]*f*sum(a) for f,a in W.items())
        q=sum(k[f]*f*sum(u*u for u in a) for f,a in W.items())
        for z in range(-7,8):
            s=B*z-t
            r=B*z*(148+z)-q
            if s%480 or r%480:
                continue
            s//=480
            r//=480
            h=2*r-s*s
            if h<0 or isqrt(h)**2!=h or (s-isqrt(h))%2:
                continue
            a,b=(s-isqrt(h))//2,(s+isqrt(h))//2
            if not 0<a<=b<=147 or a%3 or b%3:
                continue
            W[480]=(a,b)
            # The two Y entries at 480 agree. The same holds at
            # the repeated degrees in each sorted part of W.
            n=B*z*133-dot(k,Y,W)
            if n%B==0 and 0<=n<=2*B:
                return True
    return False


def main():
    profiles=list(survivors())
    seven=Counter()
    tests=Counter()
    final=Counter()
    for p,B,o,WW in profiles:
        if p==7:
            for W in WW:
                d=1000
                assert not singleton(p,B,o,W,d,True)
                seven[d]+=1
            continue

        assert p==13 and B==B13
        for W in WW:
            assert W[1728]==(5,5)
            I=tuple(f for f,L in W.items() for a in L if a%5==0)
            tests['signatures']+=1
            if irrational_1728(o,I):
                raise AssertionError('quadratic pair')
            pairs=list(rational_1728(o,I))
            if not pairs:
                continue
            tests['rational']+=1
            assert I==(1728,1728,1080)
            assert len(pairs)==2
            for Y,Z,u,v,n in pairs:
                assert set(Y[1728])=={135,140}
                assert Y[1080]==(120,)+(136,)*(len(W[1080])-1)
                assert all(Y[f]==(value,)*len(W[f]) for f,value in
                           [(675,128),(1600,135),(480,126)])
                assert all(Y.get(f,())==(value,)*len(W.get(f,()))
                           for f,value in [(300,144),(90,96)])
            final[tuple(d*k for d,k in o)]+=1

            if 90 in W:
                assert all(not singleton(p,B,o,W,90,False,Y)
                           for Y,Z,u,v,n in pairs)
                tests['90']+=1
                continue

            assert W[675]==(2,2,2)

            assert W=={1728:(5,5),1600:(3,3),1080:(2,2,10),
                       675:(2,2,2),480:(3,3)}
            # Only the sum of the two coordinates of Y at 1728 enters.
            assert not pair_480(dict(o),pairs[0][0])
            tests['480']+=1
    print('Seven, singleton test by degree',sorted(seven.items()))
    print('Thirteen, signatures after the degree 1728 rows')
    for o,n in final.items():
        print(o,n)
    print('Thirteen, counts by test',sorted(tests.items()))
    print('Remaining profiles: 0')


if __name__=='__main__':
    main()
