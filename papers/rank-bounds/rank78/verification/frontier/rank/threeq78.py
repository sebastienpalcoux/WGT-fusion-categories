"""Three packet patterns containing five, at any rank."""
from collections import defaultdict
from itertools import combinations_with_replacement,combinations,product
from functools import cache
from math import gcd,prod
from more import period
from pairs import centered,exponent_pairs
from qmom77 import d,modulus,lift,pool,traces,k,powers

def rows5(r,i,P,T,M):
    # Only require the chosen row degree to occur once.
    assert r.count(r[i])==1
    C = [d(t)*k(t,5) for t in r]
    D = d(r[i])
    A = [pool(r,i,h,T,P) for h in range(4)]
    I = [h for h in range(4) if h!=i]
    assert prod(len(A[h]) for h in I)<10**6
    for Z in product(*(A[h] for h in I)):
        n = D-sum(C[h]*x for h,x in zip(I,Z))
        if n%C[i] or n//C[i] not in A[i]:
            continue
        X = list(Z)
        X.insert(i,n//C[i])
        if powers(C,D,X,5,M):
            yield tuple(X)



CASES=[(11,13,2,60),(11,19,1,60),(13,17,1,48)]
def quartets(p,q,u,n):
    C=p*q*5
    J={5:1,p:1,q:u}
    L=period(n)
    H=16*27*gcd(C,L)*(61 if q==19 else 1)
    assert L%H==0 and L%(5*p)==0
    def k(x,t):return centered(-x*J[t],t)
    def good(t):
        a,b,c=t
        factors=[2**a,3**b,gcd(c,p),gcd(c,q)]
        if sum(v>1 for v in factors)<2:return False
        x=d(t)
        for r,j in J.items():
            if x%r:
                if 2*x<=r*max(factors):return False
                if L%r==0 and k(x,r)**2>j*(r-j)-2:return False
        return True
    codes=defaultdict(list)
    for (a,b),c in product(exponent_pairs(n),(1,p,q,p*q)):
        t=a,b,c
        if good(t):codes[d(t,L)].append(t)
    odd=[x for x in codes if x%2];even=[x for x in codes if not x%2]
    print(p,q,u,n,len(odd),len(even),sum(map(len,codes.values())),flush=True)
    W=[r for r in (p,q) if L%r==0]
    def pair(t,s):
        a,b,c=t;i,j,e=s
        if min(a,i)>=4 or min(b,j)>=3:return True
        x,y=d(t),d(s)
        if x==y:return True
        g=gcd(x,y)
        return 2*g>prod(r for r in J if x%r and y%r)
    def block(R):
        if gcd(*(d(t) for t in R))>1:return False
        if not all(pair(a,b) for a,b in combinations(R,2)):return False
        return True
    o=defaultdict(list)
    e=defaultdict(list)
    lookup=defaultdict(list)
    costs={x:k(x,5)*x for x in codes}
    @cache
    def weight(x):
        return k(x,5)*k(x,p),k(x,5)*k(x,q) if q in W else 0
    for x in odd:o[x%H].append(x)
    for x in even:
        e[x%H].append(x)
        lookup[costs[x]%L].append(x)
    old=defaultdict(list)
    print('groups',len(o),len(e),flush=True)
    # The case q=19 keeps divisibility at 19 in c. This quick
    # mixed-parity gcd check overestimates the gcd and underestimates
    # the product of omitted primes whenever y has several options.
    if q==19:
        assert all(len(v)==1 for v in codes.values())
    Qdiv={}
    for y,B in e.items():
        for x in B:
            if any(t[2]%q==0 for t in codes[x]):Qdiv[y]=True
    @cache
    def compatible(x,y):
        if q==19 and (x%27 or y%27):
            g=gcd(x,y,27*11)
            if y in Qdiv and codes[x][0][2]%q==0:g*=q
            z=5*(p if x%p and y%p else 1)
            if y not in Qdiv and codes[x][0][2]%q!=0:z*=q
            if 2*g<=z:return False
        return True
    for x,y in product(odd,e):
        if not compatible(x,y):continue
        z=e[y][0]
        a,b=weight(x);h,j=weight(z)
        old[(1-costs[x]-costs[z])%H,-1-a-h,-(u if q in W else 0)-b-j].append((x,y))
    out=set();raw=set()
    for groups in (o,e):
        for i,j in combinations_with_replacement(groups,2):
            r,s=groups[i][0],groups[j][0]
            a,b=weight(r);h,l=weight(s)
            key=(costs[r]+costs[s])%H,a+h,b+l
            for z,t in old.get(key,()):
                if groups is e and not(compatible(z,i) and compatible(z,j)):continue
                for x,y in product(groups[i],groups[j]):
                    for w in lookup.get((1-costs[x]-costs[y]-costs[z])%L,()):
                        if w%H!=t:continue
                        R=tuple(sorted((x,y,z,w)))
                        if R in raw:continue
                        if len(set(R))==4 and sum(k(v,5)for v in R):continue
                        if any(sum(k(v,r)**2 for v in R)>J[r]*(r-J[r]) for r in W):continue
                        if any(k(v,r)%J[r] and R.count(v)==1 for v in R for r in W):continue
                        for U in product(*(codes[v] for v in R)):
                            if block(U):
                                out.add(tuple(sorted(U)))
                                raw.add(R)
    compatible.cache_clear()
    weight.cache_clear()
    print('quartets',len(out),flush=True)
    return out

def check(a,lengths,bound,multiplicity):
    p,q,u,n=a
    R=quartets(*a); J={5:1,p:1,q:u}
    assert len(R)==lengths[0]
    for stage,expected in enumerate(lengths[1:]):
        n0=n;n*=3
        R=lift(R,n0,n,first=not stage)
        Z,A,B=modulus(n)
        assert all(Z%v==0 for v in J)
        def ok(t):
            K=lambda x,v:centered(-d(x,v)*J[v],v)
            return all(abs(K(x,v))**2<=J[v]*(v-J[v])-2 for x in t for v in J) and all(sum(K(x,v)**2 for x in t)<=J[v]*(v-J[v]) and sum(K(x,5)*K(x,v)for x in t)==-J[v] for v in (p,q))
        R=[r for r in R if ok(r)]
        print(n,len(R),A,B,flush=True)
        assert len(R)==expected
        U=[min([d(t) for t in r if t[0]<A and t[1]<B] or [0]) for r in R]
    print('maximum exact minimum',max(U))
    assert min(U)>0 and max(U)==bound and max(U)**4<2**120<=2**n
    R=[r for r in R if max(max(t[:2]) for t in r)<120]
    cases=0
    for r in sorted(R):
        V=tuple(d(t)for t in r)
        assert sum(d(t)*centered(-d(t,5),5) for t in r)==1
        for i,j in product(range(max(2,max(t[0]for t in r)),120),range(max(2,max(t[1]for t in r)),120)):
            M=2**i*3**j*5*p*q
            if min(V)**4<=M:continue
            if not any(all((M//v*J[v]+s)%v==0 for v in J) for s in (-1,1)):continue
            cases+=1
            print('exact case',V,i,j)
            if q==17:
                assert (p,i,j)==(13,11,5)
                assert not any(x%2 and x%17 and centered(-x,17)%2 for x in V)
                # H17 outside H5 must contain 5 in degree.
                for b,c in product(range(j+1),(5,65)):
                    x=3**b*c
                    if 2*x<=17*max(3**b,5,gcd(c,13)):
                        continue
                    u17=centered(-x,17)
                    assert not u17%2 or u17*u17>14
            else:
                assert (p,q,u,i,j)==(11,13,2,7,6)
                for T in product(traces(r,5,2,i),traces(r,5,3,j)):
                    assert not all(next(rows5(r,x,J,T,M),None)
                                   for x in range(4) if r.count(r[x])==1)
    assert cases==multiplicity
    print('CRT candidates',cases,'survivors 0')

def verify():
    check(CASES[0],(47,8,12,8),429,4)
    check(CASES[1],(210,9,4),836,0)
    check(CASES[2],(35,3),3536,2)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    verify()
