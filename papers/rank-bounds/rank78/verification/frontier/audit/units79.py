"""Independent signed congruence checks for one or two sparse primes at rank 78.

No search modules are imported. The mod p^50 check drops the sign and
all residues at the packet primes by raising to p-1. The small-exponent
check determines C by inversion.
"""
from functools import cache
from itertools import product
from math import prod,gcd

assert __debug__
rows={
    5:(9,(7,77,91,1001)), 7:(9,(55,65,85,715)), 11:(7,(35,455,595)),
    13:(7,(35,55,77,385)), 17:(5,(55,385)),
}
def sums(p,count,h):
    # Last digit nonzero. Adjoin one digit unit at a time.
    out={1}
    for _ in range(count-1):
        out|={x+p**i for i in range(0,h,2) for x in out}
    return out

@cache
def coords(p,y):
    # On units modulo p^50 raised to p-1, solve for the exponent
    # of y^(p-1), one base-p digit at a time using the linear term.
    assert p in rows and y in (2,3)
    B=p**50
    v=pow(y,p-1,B)
    assert (v-1)%p==0 and (v-1)%(p*p)!=0
    inverse=pow((v-1)//p,-1,p)
    undo=[]
    steps=[]
    for h in range(49):
        base=p**h
        u=pow(v,base,B)
        assert (u-1)%((base)*p)==0 and ((u-1)//(base*p))*inverse%p==1
        undo.append([pow(u,-k,B) for k in range(p)])
        steps.append(base)
    @cache
    def get(w):
        target=pow(w,p-1,B)
        n=0
        for a,z in zip(steps,undo):
            t=(target//(a*p))*inverse%p
            n+=a*t
            target=target*z[t]%B
        assert target==1 and pow(v,n,B)==pow(w,p-1,B)
        return n
    return get

def large(p,K):
    X=p**49
    assert X>2**79
    C=sums(p,4,50)
    assert len(C)==3276
    best=X
    for x,y in ((2,3),(3,2)):
        # Use two as reference at every p. In particular at p=11
        # the base three already satisfies 3^10 = 1 mod 121.
        c=coords(p,2)
        g=gcd(c(y),X)
        Y=X//g
        assert Y>2**79
        inv=pow(c(y)//g,-1,Y)
        # c(y)*e = -f*c(x)-c(K)-c(C) modulo p^49.
        # Bucket modulo g before dividing by g. The least possible
        # e is the nearest cyclic difference in a matched bucket.
        vals={}
        for t in C:
            q,r=divmod(c(t),g)
            vals.setdefault(r,[]).append(q*inv%Y)
        from bisect import bisect_right
        for line in vals.values():line.sort()
        for f in range(2,120):
            q,r=divmod(-c(x)*f-c(K),g)
            if r not in vals:continue
            z=q*inv%Y
            line=vals[r]
            idx=bisect_right(line,z)-1
            best=min(best,(z-line[idx])%Y)
        for w in (x,K):
            assert c(w**2)==2*c(w)%X
        assert c(2)==1
    assert best>2**79
    return best

def valid(c,p,g,n):
    if c%p==0:return False
    for _ in range((g-1)//2):
        c,t=divmod(c,p*p)
        n-=t
        if n<0:return False
    return c==0

def packet_signs(t,Q):
    for q in Q:
        if t%q:return False
        s=t//q
        if (s-1)%q and (2*s-1)%q:return False
    return True

def small(p,K,n):
    # One exponent less than 120, the other less than 2500.
    Q=[q for q in (5,7,11,13,17) if K%q==0]
    assert prod(Q)==K and min(Q)<=7
    assert (3**119*p**49*K)**5 < 2**2500
    F=p**n
    C=sums(p,4,n)
    C|={F-u for u in C}
    pts=set()
    for x,y in ((2,3),(3,2)):
        B=[pow(y,-i,F) for i in range(2,2500)]
        for f in range(2,120):
            z=x**f*K
            t=pow(z,-1,F)
            for e,inv in enumerate(B,2):
                if t*inv%F not in C:continue
                u=z*y**e
                for g in range(n,50,2):
                    pg=p**g
                    if (z*pg)**(min(Q)-2)<=y**e:continue
                    m=u*pg
                    for eps in (-1,1):
                        if not packet_signs(m*eps,Q):continue
                        c=pow(eps*u,-1,pg)
                        if valid(c,p,g,4):
                            a,b=(f,e) if x==2 else (e,f)
                            pts.add((a,b,g,c))
    assert pts==({(116,140,9,15676)} if (p,K)==(5,91) else set())
    return sorted(pts)

def height():
    # Check all low-height cases against both inequalities directly.
    pts=set()
    powers5=[(g,5**g) for g in range(3,50,2)]
    for a in range(2,650):
        for b in range(2,430 if a<17 else 9):
            v=7*2**a*3**b
            for g,w in powers5:
                if (2**a*w)**5<7*3**b or (3**b*w)**5<7*2**a:continue
                sign=(v*w//7)%7
                if sign not in (1,6):continue
                c=pow(v if sign==1 else -v,-1,w)
                if valid(c,5,g,3):pts.add((a,b,g,c))
    expect={(a,7*a-6,3,3) for a in range(2,7)}|{(a,7*a-48,3,2) for a in range(8,17)}
    expect|={(16,6,5,3),(37,4,3,1),(44,2,3,3)}
    assert pts==expect
    print('Height table',sorted(pts))

def paired(p,index):
    # Reservation at 5 forces both exponents below 1100 as soon as
    # one misses its threshold and both sparse exponents are <41.
    from collections import defaultdict
    primes={5:1}
    if index:primes[7]=index
    K=prod(primes)
    assert (max(2**59,3**37)*p**39*13**39*K)**3 < 2**1100
    candidates=[]
    for a,b in product(range(3,41,2),repeat=2):
        P=p**a
        Q=13**b
        W=P*Q*K
        C=W//P+W//Q+sum(j*(W//r) for r,j in primes.items())
        # For either small exponent, multiply by C and match its
        # signed inverse among possible values of the other power.
        for x,y,A in ((2,3,60),(3,2,38)):
            seen=defaultdict(list)
            v=1
            for j in range(1,1100):
                v=v*y%W
                if j>=2:seen[v].append(j)
            r=pow(x*C,-1,W)
            t=pow(x,-1,W)
            for i in range(2,A):
                r=r*t%W
                for z in (r,W-r):
                    for j in seen.get(z,()):
                        M=x**i*y**j*W
                        if not all((m*(M//q//s))**((q-1)//m-1) > q**((q-1)//m-1)*s
                                   for s in (x**i,y**j,P,Q) for q,m in primes.items()):continue
                        candidates.append((x,i,j,a,b))
    assert not candidates
    # One exponent at least 41. Check both <60 and <38 tails.
    floors={7:21,11:17,13:15}
    for r,s in ((p,13),(13,p)):
        d=floors[s]
        assert s**((d-1)//2)<=300000000<s**((d+1)//2)
        T=r**40
        c=coords(r,2)
        assert T>2**79
        for x,y,A in ((2,3,60),(3,2,38)):
            g=gcd(c(y),T)
            B=T//g
            iv=pow(c(y)//g,-1,B)
            least=B
            for a,b in product(range(2,A),range(3,d,2)):
                z=-c(K)-a*c(x)-b*c(s)
                if z%g==0:least=min(least,(z//g)*iv%B)
            assert least>2**79
    print('Double sparse',p,13,primes,'no small first exponent unless both powers are high')

if __name__=='__main__':
    for p,(n,packets) in rows.items():
        for K in packets:
            print('Sparse',p,'packets',K,'lower residue',large(p,K),
                  'small cases',small(p,K,n),flush=True)
    for p,K in ((7,95),(11,91),(11,665),(13,595),(17,455)):
        print('Further sparse',p,'packets',K,'lower residue',large(p,K))
    height()
    for p,j in ((7,0),(11,1),(11,2)):paired(p,j)
    print('Every signed sparse-power check passed.')
