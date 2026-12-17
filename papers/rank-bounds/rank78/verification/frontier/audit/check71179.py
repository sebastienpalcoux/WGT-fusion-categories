"""Independent signed-lift replay of the sparse-eleven case of sq:h7q78(2).

Use only signed degrees w_i and the moving or fixed orbit type. The
coefficients at seven do not have to be enumerated. No rank code is
imported. The final residue obstruction uses moduli 1024 and 769.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod
assert __debug__
P=(2,3,11)
STEPS=((12,(4,2,1)),(60,(4,2,1)),(180,(4,3,1)),(540,(4,4,1)),
       (1620,(4,5,1)),(3240,(5,5,1)),(6480,(6,5,1)),(71280,(6,5,2)))

def center(x,q):return (x+q//2)%q-q//2
def moduli(n,H):
    common=gcd(*(p**n-1 for p in P))
    # At period 12, threshold one distinguishes presence even without a factor of eleven.
    L=common*2**H[0]*3**H[1]*(11**H[2] if n%10==0 else 1)
    assert L%455==0
    for p,h in zip(P,H):assert pow(p,n+h,L)==pow(p,h,L)
    return L

def next_rows(seed,n,H,prev):
    L=moduli(n,H)
    base=() if prev is None else prev
    if prev is not None:
        old,G=prev
        assert n%old==0 and L%moduli(old,G)==0
    @lru_cache(None)
    def choices(orig,moving):
        a,b,c,f=orig
        axis=[]
        for i,x in enumerate((a,b,c)):
            # First stage distinguishes zero from positive exponents.
            if not base:axis.append(range(1,n+H[i]) if x else (0,))
            elif x<G[i]:axis.append((x,))
            else:axis.append(range(x,n+H[i],old))
        rows=defaultdict(list)
        for x in product(*axis):
            d=f*prod(pow(p,e,L) for p,e in zip(P,x))%L
            residue=3 if moving else 6
            if d%7!=residue:
                if (-d)%7!=residue:continue
                d=(-d)%L
            if (abs(center(d,5))>1 or abs(center(d,13))>3):continue
            rows[d].append((*x,f))
        return rows
    def good(row):
        for x,y in combinations(row,2):
            v=[min(a,b) for a,b in zip(x[:3],y[:3])]
            if any(r>=h for r,h in zip(v,H)):continue
            g=gcd(x[3],y[3])*prod(p**r for p,r in zip(P,v))
            extra=prod(q for q in (5,13) if x[3]*y[3]%q)
            if 2*g<=7*extra:return False
        return True
    out=set()
    for triple in seed:
        T=[choices(c,i==0) for i,c in enumerate(triple)]
        # Solve for the term with the largest list.
        u,v,w=sorted(range(3),key=lambda i:len(T[i]))
        vals=[0]*3
        for a in T[u]:
            for b in T[v]:
                c=(1-a-b)%L
                if c not in T[w]:continue
                vals[u],vals[v],vals[w]=a,b,c
                for q in (5,13):
                    s,t,r=map(lambda d:center(d,q),vals)
                    if s+t+r!=1 or 2*s*s+t*t+r*r>q-1:break
                else:
                    for row in product(*(T[i][x] for i,x in enumerate(vals))):
                        if good(row):out.add(row)
    choices.cache_clear()
    return out

def start():
    def unpack(mask):
        return (mask&1,(mask>>1)&1,(mask>>2)&1,5**((mask>>3)&1)*13**((mask>>4)&1))
    masks=[x for x in range(1,31) if x.bit_count()>=2]
    for b,c in combinations(masks,2):
        if b&c:
            for a in masks:
                if a&b and a&c and not a&b&c:
                    yield tuple(map(unpack,(a,b,c)))

def last(rows):
    # Both deficient at eleven implies an additional factor eleven.
    for row in rows:
        for x,y in combinations(row,2):
            if x[2]%2 and x[2]>1 or y[2]%2 and y[2]>1:continue
            v=[min(a,b) for a,b in zip(x[:3],y[:3])]
            if any(r>=h for r,h in zip(v,(6,5,2))):continue
            g=prod(p**r for p,r in zip(P,v))*gcd(x[3],y[3])
            if 2*g<=77*prod(q for q in (5,13) if x[3]*y[3]%q):break
        else:yield row

def verify():
    rows=start()
    prev=None
    for (n,H),want in zip(STEPS,(4263,404,8,8,8,7,6,7)):
        rows=next_rows(rows,n,H,prev)
        print('Signed lift',n,'remaining',len(rows),flush=True)
        assert len(rows)==want
        prev=n,H
    final=list(last(rows))
    assert final==[((2,3,71281,5),(9,0,0,13),(0,0,71281,65))]
    print('Deficient-pair test',final)
    # Middle gcd values 4 and 13 force full eleven-power on both sides.
    assert 2*max(gcd(540,13*512),gcd(65,13*512))<77
    assert [(-540*11)%7,(13*512)%7,(-65*11)%7]==[3,6,6]
    # 13*2^a=1+605*11^gamma. Use a>=10 since gamma>=3.
    assert 13*512<1+605*11**3
    assert pow(11,256,1024)==1
    assert [e for e in range(256) if (1+605*pow(11,e,1024))%1024==0]==[129]
    assert pow(2,8*71280,769)==pow(11,3*256,769)==1
    S={13*pow(2,9+i*71280,769)%769 for i in range(8)}
    T={(1+605*pow(11,129+256*i,769))%769 for i in range(3)}
    assert len(S)==8 and len(T)==3 and not S&T
    print('Disjoint residues modulo 769',sorted(S),sorted(T))

if __name__=='__main__':verify()
