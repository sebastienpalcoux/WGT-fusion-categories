"""Tests for simultaneous simple isolated primes 7,11."""
from math import gcd
from itertools import product
from functools import lru_cache
from collections import Counter, defaultdict
def paired(n=60):
    L = 9*7*11*gcd(3**n-1,7**n-1,11**n-1)
    assert L==6814407600
    from functools import lru_cache
    @lru_cache(None)
    def values(c,t):
        A = {(c*pow(3,u,L))%L:u for u in range(2,n+2)}
        return {x:u for x,u in A.items() if (x+1)%t==0}
    rows = []
    for a in range(2,2+n):
        P = pow(7,2*a-1,L)
        P0 = pow(7,a-1,L)
        for b in range(2,2+n//2):
            Q = pow(11,2*b-1,L)
            for al,be in ((0,1),(1,0)):
                for x in range(1+be):
                    for y in range(2):
                        X = P0 if x else P
                        Y = P0 if y else P
                        C = -5*Y*Q%L
                        D = (-1-C)%L
                        for sign in (1,-1):
                            A = values(sign*5**al*Q,7)
                            for B,w in values(-sign*5**be*X,11).items():
                                u = A.get((D-B)%L)
                                if u is not None:
                                    rows.append((a,b,al,x,y,sign,u,w))
    assert not rows
    print("Single phase multiplicities 7,11, eight odd positions   triples 0")

def rare(n=60):
    C=gcd(*(t**n-1 for t in (2,3,7,11)))
    L=16*9*7*11*C
    assert L==6814407600
    odd=(3,7,11)
    powers={t:tuple(pow(t,i,L) for i in range(1,n+{2:4,3:2,7:1,11:1}[t])) for t in (2,*odd)}
    for t in powers:
        h={2:4,3:2,7:1,11:1}[t]
        assert pow(t,h,L)==pow(t,h+n,L)
    def candidates(p,even,omit_s=False):
        # An odd degree (or its matching even degree) contains 5,
        # omits p and, among the two other odd primes, has at least r.
        t,u=(q for q in odd if q!=p)
        if even:
            P=powers[t] if not omit_s or t!=s else (1,)
            Q=powers[u] if not omit_s or u!=s else (1,)
            B=powers[2][3:] if omit_s and s!=3 else powers[2]
        else:
            P=powers[t]
            Q=powers[u][::2] if u==11 else powers[u]
            B=(1,)
        R=set()
        for i,j,h in product(P,Q,B):
            d=(5*h*i*j)%L
            if (d+1)%p==0:R.add(d)
            if (d-1)%p==0:R.add(-d%L)
        return sorted(R)
    def first(p,r,required):
        # Both first labels omit five. Their signed residues
        # modulo five are -1. Here the odd one contains 3.
        if s==3 and required: return set()
        R=set()
        P=(1,) if required and s==7 else powers[7][::(2 if required else 1)]
        Q=(1,) if required and s==11 else powers[11][::(2 if required else 1)]
        if not required and s==7:P=P+(1,)
        if not required and s==11:Q=Q+(1,)
        for i,j,h in product(powers[3],P,Q):
            d=i*j*h%L
            if d%p or d%r:continue
            if d%5==1:d=-d%L
            if d%5==4 and (not required or (d+1)%s==0):R.add(d)
        return R
    for s in odd:
        p,r=(q for q in odd if q!=s)
        A2,A3=candidates(p,False),candidates(r,False)
        V=first(p,r,True)
        # Case s divides the shift. Use a1 - 1 - 2 e1 = a2 + a3.
        zero=[]
        if V:
            W=set()
            for i,x,y in product(powers[2],powers[p],powers[r]):
                d=i*x*y%L
                if (d+1)%(5*s)==0: W.add(d)
                if (d-1)%(5*s)==0: W.add(-d%L)
            summ={}
            for a,b in product(A2,A3):
                summ.setdefault((a+b)%L,[]).append(a)
            E2=set(candidates(p,True))
            E3=set(candidates(r,True))
            hits=0
            for a,e in product(V,W):
                for x in summ.get((a-1-2*e)%L,()):
                    c=(x+e-a)%L
                    d=(-1-e-x)%L
                    if c in E2 and d in E3:
                        zero.append((a,x,(d-e+a)%L,e,c,d))
                        hits+=1
            print('zero',s,len(V),len(W),len(A2),len(A3),len(E2),len(E3),hits,flush=True)
        # Case s does not divide the shift. Then neither e2 nor e3
        # contains s. Split by one residue mod s to bound memory.
        E2,E3=candidates(p,True,True),candidates(r,True,True)
        U=first(p,r,False)
        count=0
        hits=[]
        for v in range(1,s):
            table={}
            for d in E3:
                if d%s!=v:continue
                for b in A3:table.setdefault((d-b)%L,[]).append(d)
            for c in E2:
                if c%s!=v:continue
                for x in A2:
                    key=(c-x)%L
                    for d in table.get(key,()):
                        count+=1
                        a=(-1-c-d)%L
                        if a not in U:continue
                        e=(a+key)%L
                        hits.append((a,x,(d-key)%L,e,c,d))
        print('nonzero',s,len(A2),len(A3),len(E2),len(E3),len(U),count,len(hits),flush=True)
        test(s,True,zero)
        test(s,False,hits)



L=6814407600
n=180
N=16*27*7*11*gcd(*(p**n-1 for p in (2,3,7,11)))
assert N%L==0
bases=(2,3,7,11)
heights={2:4,3:3,7:1,11:1}
for p in bases:
    h=heights[p]
    assert pow(p,h,N)==pow(p,h+n,N)

@lru_cache(None)
def powers(p):
    D=defaultdict(set)
    for a in range(1,n+heights[p]):
        val=pow(p,a,N)
        D[val%L].add(val)
    return D

def lifts(base,forms,targets):
    out=defaultdict(set)
    for primes in forms:
        for x in product(*(powers(p) for p in primes)):
            v=base
            for t in x:v=v*t%L
            if v not in targets and -v%L not in targets:continue
            for t in product(*(powers(p)[z] for p,z in zip(primes,x))):
                w=base
                for y in t:w=w*y%N
                if v in targets:out[v].add(w)
                if -v%L in targets:out[-v%L].add(-w%N)
    return out

def test(s,zero,rows):
    if not rows:return
    p,r=[q for q in bases[1:] if q!=s]
    lists=[set(col) for col in zip(*rows)]
    A=lifts(1,[(p,r),(p,r,s)],lists[0])
    U=lifts(5,[(r,s)],lists[1])
    V=lifts(5,[(p,s)],lists[2])
    C=lifts(5,[(2,r,s) if zero else (2,r)],lists[4])
    D=lifts(5,[(2,p,s) if zero else (2,p)],lists[5])
    total=0
    hits=set()
    for a,x,y,e,c,d in rows:
        T=defaultdict(list)
        for Y,W in product(V[y],D[d]):
            T[(W-Y)%N].append(W)
        for X,Z in product(U[x],C[c]):
            key=(Z-X)%N
            for W in T.get(key,()):
                total+=1
                B=(-1-Z-W)%N
                if B not in A[a]:continue
                hits.add((B,X,(W-key)%N,(B+key)%N,Z,W))
    print('s',s,'zero',zero,'rows',len(rows),'pairs',total,'hits',len(hits),flush=True)
    assert not hits
def verify():
    paired()
    rare()
if __name__=='__main__':
    verify()
