"""Independent modular checks of two late square-dimension reductions through rank 74.

No project imports. The moduli are decimal integers chosen for the tests.
The powers are iterated until an actual repeat, even for nonunit bases.
The double-seven test replaces the last period lift by a dyadic trace.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod


class Orbit:
    def __init__(self,p,m):
        self.p = p
        self.m = m
        self.index = {}
        v=1
        while v not in self.index:
            self.index[v]=len(self.index)
            v=v*p%m
        self.threshold=self.index[v]
        self.period=len(self.index)-self.threshold
        self.values=tuple(self.index)
        assert len(self.index)>self.threshold>0

    def exps(self,present,previous):
        if not present:
            return [0]
        if previous is None:
            return range(1,len(self.index))
        # Choose by actual residues, irrespective of equality of the periods.
        modulus,residue=previous
        assert self.m%modulus==0
        return [i for i,v in enumerate(self.values) if i>0 and v%modulus==residue]


def double_seven():
    # Supports are sets of actual primes. Use the two fixed places in either
    # order. Sort their supports once to prevent a double count.
    supports=[set(s) for k in (2,3) for s in combinations([2,3,5,11],k)]
    starts=[]
    for X,Y,Z in product(supports,repeat=3):
        if sorted(Y)>=sorted(Z):
            continue
        if X&Y&Z or not all((X&Y,Y&Z,Z&X)):
            continue
        if sum(5 in row for row in [X,Y,Z])!=2:
            continue
        starts.append(tuple(tuple(sorted(s)) for s in (X,Y,Z)))
    print('Double seven, distinct support patterns',len(starts))
    old=None
    keys=(2,3,11)
    deck=[(s,(None,)*3) for s in starts]
    for M,expected in [(6_814_407_600,38),(2_601_256_998_740_400,3),
                       (124_708_934_978_441_512_498_800,1)]:
        orbit={p:Orbit(p,M) for p in keys}
        assert M%35==0 and orbit[11].period%2==0
        @lru_cache(None)
        def term(s,r,prev):
            bins=defaultdict(list)
            exps=[orbit[p].exps(p in s, None if prev is None else (old,prev[i]))
                  for i,p in enumerate(keys)]
            for a,b,c in product(*exps):
                h=5 if 5 in s else 1
                raw=h*2**a*3**b*11**c
                for sign in [1,-1]:
                    u=raw*sign
                    if (r*u+1)%7:
                        continue
                    if h==1 and u%5!=1:
                        continue
                    # The actual degree could be larger only when some
                    # represented power can recur at a later exponent.
                    exact=all(e<orbit[p].threshold for p,e in zip(keys,(a,b,c)))
                    if exact and raw*10<=1331:
                        continue
                    bins[u%M].append((a,b,c,h))
            return bins
        def good(s,t):
            for i,j in [(0,1),(1,2),(2,0)]:
                a,b=s[i],s[j]
                need=7
                if a[2]%2==b[2]%2==0:
                    need*=11
                actual=1
                for k,p in enumerate(keys):
                    q=min(a[k],b[k])
                    if q>=orbit[p].threshold:
                        # Gcd may be arbitrarily large here. Give full credit.
                        actual=100
                        break
                    actual*=p**q
                actual*=gcd(a[3],b[3])
                if 2*actual<=need:
                    return False
            return True
        count=Counter()
        new=[]
        for support,prev in deck:
            A,B,C=[term(s,r,u) for s,r,u in zip(support,(2,1,1),prev)]
            D=[A,B,C]
            i,j,k=sorted(range(3),key=lambda u:len(D[u]))
            for x,y in product(D[i],D[j]):
                z=(1-x-y)%M
                if z not in D[k]:
                    continue
                vals={i:x,j:y,k:z}
                for choice in product(*(d[vals[w]] for w,d in enumerate(D))):
                    if not good(choice,orbit):
                        continue
                    count[choice]+=1
                    residues=tuple(tuple(orbit[p].values[e] for p,e in zip(keys,x))
                                   for x in choice)
                    new.append((support,residues))
        assert set(count.values())=={1}
        print('Double seven, modulus',M,'initial intervals and periods',
              [(p,o.threshold,o.period) for p,o in orbit.items()],'survivors',len(count))
        assert len(count)==expected
        deck=new
        old=M
        term.cache_clear()
    # x is the signed moving degree and y,z are fixed. Orient these fixed
    # degrees by parity. Each term is entered as e_2,e_3,e_11,5^{e_5}.
    assert len(count)==1
    x,y,z=next(iter(count))
    if y[0]==0:
        y,z=z,y
    assert (x,y,z)==((3,3,1,1),(1,5,0,5),(0,0,1,5))
    print('Double seven, terminal row',x,y,z)
    # M_2 >= 8. Signed terms at the two moving positions are zero modulo 8.
    # The fixed coefficient magnitudes are two, with v2(2y)=2 and v2(2z)=1.
    # Both fixed positions must lie in P2 by the packet trace modulo 8.
    masks={(a,b) for a,b in product([0,1],repeat=2) for unit in (2,6)
           if (4+unit-2)%8==0 and (4*a+unit*b-2)%8==0}
    assert masks=={(1,1)} and not (set(keys[i] for i in range(3) if y[i])
                                 & set(keys[i] for i in range(3) if z[i]))
    assert 2*5<=2*7
    print('Double seven, P2 traces',masks,'joint gcd obstruction 10 <= 14')


def odd_triples():
    # A single modulus suffices. Each power is reduced using its own orbit.
    M=2_601_256_998_740_400
    assert M%(3*7*13)==0
    T,U,V=(Orbit(p,M) for p in (3,7,13))
    assert (T.threshold,U.threshold,V.threshold)==(3,1,1)
    I=range(1,len(U.index))
    J=range(1,len(V.index))
    H=range(2,len(T.index))
    factors=(-1,1,-5,5)
    # b is shared in X,Y, and a is shared in X,Z. Filter first by the
    # necessary local residues. Neither 3^u nor 3^v is lifted from a seed.
    Y={b:[d*pow(13,2*b+1,M)*T.values[u]%M
          for d,u in product(factors,H) if (d*pow(13,2*b+1,M)*T.values[u]+1)%7==0]
        for b in J}
    Z={a:{e*pow(7,c,M)*T.values[v]%M for e,v in product(factors,H)
          for c in ([a,2*a+1] if abs(e)==5 else [2*a+1])
          if (1+e*pow(7,c,M)*T.values[v])%13==0} for a in I}
    tested=0
    for a,b,d in product(I,J,factors):
        for c in ([a,2*a+1] if abs(d)==5 else [2*a+1]):
            x=d*pow(7,c,M)*pow(13,2*b+1,M)%M
            if (x+1)%3:
                continue
            for y in Y[b]:
                tested+=1
                assert (-1-x-y)%M not in Z[a]
    print('Odd triples, direct modulus',M,'all three local exponent periods',
          [o.period for o in (T,U,V)],'checks',tested,'survivors 0')


def pair_713():
    # Directly verify the lower bound split for alpha,beta. Start with the
    # periodic projection at 5,7,13, then check all small powers in both orders.
    residues=[]
    for a,b,h,k,s in product(range(12),range(12),range(6),range(2),(1,-1)):
        t=2**a*3**b
        p,q=7**(2*h+1),13**(2*k+1)
        if (t*p*q-s)%5 or (5*t*p-s)%13 or (5*t*q-s)%7:
            continue
        residues.append((a,b,h,k,s))
    assert len(residues)==12
    assert all(a%2==b%2==0 and s==1 and (a+2*h)%12==0
               for a,b,h,k,s in residues)
    assert all(pow(p,12,r)==1 for p in (2,3,7,13) for r in (5,7,13) if p!=r)
    assert all(pow(13,4,r)==1 for r in (5,7))
    assert all((a>=8 or 2*h+1>=7) for a,b,h,k,s in residues if a>=2)
    # Unlike the main proof, explicitly demand that q>p and iterate all
    # powers through the upper limit; no modular loop stopping rule.
    @lru_cache(None)
    def powers(p,top):
        seq=[]
        x=p**3
        while x<=top:
            seq.append(x)
            x*=p*p
        return seq
    checks=0
    for a,b in product(range(2,82,2),repeat=2):
        t=5*2**a*3**b
        for p0,q0 in ((7,13),(13,7)):
            for p in powers(p0,2*t+1):
                for q in powers(q0,t*p+1):
                    if q<=p:
                        continue
                    checks+=1
                    assert (t*p-1)%q or (t*q-1)%p or (t//5*p*q-1)%5
    print('Single seven and thirteen, ordered power checks',checks,'survivors 0')


if __name__=='__main__':
    double_seven()
    odd_triples()
    pair_713()
