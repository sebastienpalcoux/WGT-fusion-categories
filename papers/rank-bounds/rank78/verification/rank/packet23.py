"""Packets at five, seven and q=23 or q=31."""
from functools import lru_cache
from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod
from collections import defaultdict
from pairs import centered
from more import legitimate

def check(q,j,n):
    P=(5,7,q); J=(1,j,1)
    C=35*q
    D=3 if n%18==0 else 2
    L=16*3**D*gcd(2**n-1,3**n-1)
    assert L%C==0 and pow(2,n+4,L)==16 and pow(3,n+D,L)==3**D
    @lru_cache(None)
    def k(x):return tuple(centered(-x,p)for p in P)
    def valid(a,b,c):
        if not legitimate(a,b,c,P,J):return False
        d=2**a*3**b*c
        return all((z*t)**2<=t*(p-t)-2 for p,t,z in zip(P,J,k(d)))
    factors=tuple(c for c in range(1,C+1)if C%c==0)
    def odd():
        small=set()
        b=0
        while 3**b<=(1+C)**2:
            for c in factors:
                if valid(0,b,c):small.add(c*3**b)
            b+=1
        V=small|{-x for x in small}
        for x,y in product(V,V):
            z=-1-x-y
            if x<=y<=z and z in V and all(gcd(a,b)>1 for a,b in combinations((x,y,z),2)):
                print("odd",x,y,z,flush=True)
                return False
        return True
    assert j==1 and q in (23,31) and odd()
    def pair(x,y):
        g=gcd(x,y,3**D*16*C)
        if not g%16 or not g%3**D:return True
        return g>prod(p for p in P if x%p and y%p)
    def row(S):
        return all(sum((t*k(x)[i])**2 for x in S)<=t*(p-t)
                   for i,(p,t) in enumerate(zip(P,J)))
    A=[];B=[];T=[]
    E=defaultdict(list)
    for a,b,c in product(range(n+4),range(n+3),factors):
        if not valid(a,b,c):continue
        d=2**a*3**b*c%L
        if a:
            E[2*d%L].append(d); E[-2*d%L].append(-d)
        else:
            if d%5:A.append(d)
            else:
                if d%q:B.append(d)
                T.append(d)
    assert not any(x%q for x in A)
    stats=(q,n,L,len(A),len(B),len(T),len(E))
    signs=tuple(product((-1,1),repeat=3))
    np=nt=0; hits=set()
    for x,y in product(A,B):
        if not pair(x,y):continue
        for z in T:
            if z%q and z<y:continue
            if not pair(x,z) or not pair(y,z):continue
            S=x,y,z
            if not all((a+b+c)%2 for a,b,c in zip(k(x),k(y),k(z))) or not row(S):continue
            nt+=1
            matches=[]
            for sx,sy,sz in signs:
                for e in E.get((-1-sx*x-sy*y-sz*z)%L,()):
                    if not all(sx*a+sy*b+sz*c+2*r==1 for a,b,c,r in zip(k(x),k(y),k(z),k(e))):continue
                    if not all(pair(d,e)for d in S):continue
                    matches.append((sx,sy,sz,e));np+=1
            for a,b in combinations(matches,2):
                if sum(i!=j for i,j in zip(a[:3],b[:3]))!=2:continue
                e,f=a[3],b[3]
                if pair(e,f) and row((*S,e,f)):hits.add((S,a,b))
    assert not hits
    return (*stats,nt,np)


def small(q,j,h=4):
    P=(5,7,q);J=(1,j,1)
    assert 3**9>1+4*2**h*7*q
    D={}
    for a,b,c in product(range(h+1),range(33),(1,7,q,7*q)):
        F=[x for x in [2**a,3**b,gcd(c,7),gcd(c,q)]if x>1]
        if len(F)<2:continue
        d=2**a*3**b*c
        k=tuple(centered(-u*d,p)for u,p in zip(J,P))
        if any(x*x>u*(p-u)-2 or (x and 2*d<=p*max(F)) for x,u,p in zip(k,J,P)) or abs(k[0])!=1:continue
        D[d]=k
    def pair(x,y):
        return 2*gcd(x,y)>prod(p for p in P if x%p and y%p and not(p==7 and j==2 and x==y))
    T=defaultdict(list)
    for x,y in combinations_with_replacement(D,2):
        if pair(x,y):
            T[D[x][0]*x+D[y][0]*y].append((x,y))
    out=set()
    for v in T:
        for a,b in product(T[v],T.get(1-v,())):
            S=tuple(sorted((*a,*b)))
            if any(not pair(x,y)for x,y in combinations(S,2)):continue
            if any(sum(D[x][i]**2 for x in S)>u*(p-u)for i,(p,u)in enumerate(zip(P,J))):continue
            if any(sum(D[x][0]*D[x][i] for x in S)!=-J[i]for i in (1,2)):continue
            if j==2:
                Y=[x for x in S if abs(D[x][1])==1]
                if Y and (len(Y)!=2 or len(set(Y))!=1):continue
            out.add(S)
    return len(D),out


def seven_rows(q, j, P):
    L = 16*9*gcd(2**P-1,3**P-1)
    assert pow(2,P+4,L)==16 and pow(3,P+3,L)==27
    assert L % (16*9*5*7*q) == 0 and q < 32

    def packet7(t):
        for (a,b),c in product(product(range(P+4),range(P+3)), (1,5,q,5*q)):
            d = 2**a*3**b*c
            f = max(2**a,3**b, q if c % q == 0 else 1, 5 if c % 5 == 0 else 1)
            if 2*d <= 7*f or (c % q and 2*d <= q*f):
                continue
            u,v,w = centered(-t*d,7), centered(-d,5), centered(-j*d,q)
            if abs(u) != 1 or abs(v) > 1 or t*w*w > j*(q-j):
                continue
            yield (d % L, u, v, w)

    fixed = list(packet7(1))
    index = defaultdict(list)
    for f in fixed:
        index[f[0]*f[1] % L].append(f)
    out = set()
    odd = [y for y in fixed if y[0]%2]
    for x in packet7(2):
        # If the moving degree is even, one fixed degree is odd.
        for y in (fixed if x[0]%2 else odd):
            for z in index.get((1-x[0]*x[1]-y[0]*y[1]) % L, ()):
                A = (x, min(y,z), max(y,z))
                if gcd(*(u[0] for u in A),L) != 1:
                    continue
                if min(gcd(u[0],v[0],L) for u,v in combinations(A,2)) < 4:
                    continue
                if sum(u[2] != 0 for u in A) != 1:
                    continue
                if sum(u[1]*u[2] for u in A) != -1:
                    continue
                if sum(u[1]*u[3] for u in A) != -j:
                    continue
                if sum(u[3]**2 for u in A)+x[3]**2 > j*(q-j):
                    continue
                out.add(A)
    return sorted(out)



def verify():
    assert not seven_rows(23,1,132)
    W=16*9*gcd(2**60-1,3**60-1)
    R=seven_rows(31,1,60)
    assert R==[((4542938865,1,0,0),(496,1,-1,0),(4542939360,-1,0,1))]
    rep={x[0]:[] for x in R[0]}
    for i,b,c in product(range(64),range(63),(1,5,31,155)):
        d=2**i*3**b*c%W
        if d in rep:rep[d].append((i,b,c))
    assert list(rep.values())==[[(0,61,155)],[(4,0,31)],[(6,61,5)]]
    L=16*27*gcd(2**180-1,3**180-1)
    assert pow(2,184,L)==16 and pow(3,183,L)==27
    assert not any((155*3**i+31*2**j-5*3**h*2**k-1)%L==0
                   for i,h,j,k in product(range(61,183,60),range(61,183,60),
                                           range(4,184,60),range(6,184,60)))
    assert small(23,1)==(163,{(161,414,504,756)})
    assert small(31,1)==(157,set())
    for q,n in ((23,132),(31,60)):
        C=35*q
        low=[(a,b,e) for a,b,e in product((2,3,4),range(n),(-1,1))
             if all((2**a*3**b*(C//p)+e)%p==0 for p in (5,7,q))]
        assert q!=23 or low==[(3,107,-1)]
    results=[check(q,1,n)for q,n in ((23,132),(31,60))]
    assert results==[(23,132,100966320,112,48,273,27830,201744,1855),
                     (31,60,6814407600,52,21,126,25444,24129,10)]
    print("Packets at 23,31 with seven",results,"no compatible pattern pairs")

if __name__=="__main__":
    verify()
