"""Two variable primes with an arbitrary exponent on the first. Requires both.py."""
from math import gcd,isqrt,prod,lcm
from functools import lru_cache
from itertools import product
from collections import Counter
import both as b
from cyclic import cyclic

@lru_cache(None)
def eligible(p,m,g):
    # possible indices of the p-cycle on ternary orbits in the full orbit
    s=[]
    for n in range(1,13):
        if (p-1)%n or m%n or p-1>n*g:continue
        w=m//n
        if n!=11:s.append(w)
    return s

@lru_cache(None)
def eprice(m,k,z):
    """Least squared cost of m integers all z mod 3 with total k."""
    if (k-z*m)%3:return 10**6
    r=z+3*((k-z*m)//(3*m))
    return m*r*r+(2*r+3)*(k-r*m)

def outer(p,I,a,T,r,gcd_cap):
    m=(1,)+tuple(v[0] for v in I)
    n=len(m)
    R=[[36*m[i]*(i==j)-sum(m[h]*u[i]*u[j] for h,u in enumerate(T)) for j in range(n)] for i in range(n)]
    assert b.psd(R)
    root=[(1,1,a)]+I
    fixed=[1]+[int(eligible(p,v,gcd_cap[d])==[1]) for v,d,_ in I]
    if not all(eligible(p,v,gcd_cap[d]) for v,d,_ in I):return

    spare=[36-sum(eprice(m[j],z,root[i][1]*root[j][1]%3) for j,z in enumerate(T[i]))
           if fixed[i] else 1000000 for i in range(n)]
    for i in range(1,n):
        if fixed[i]:
            least=cyclic(m[i]).get(T[i][i],1000000)
            spare[i]-=least-eprice(m[i],T[i][i],1)
    if min(spare)<0:return
    # Additional rows written on the vacuum and the listed orbits.
    P=[]
    for k in (1,2,4,5):
        for s in range(1,R[0][0]//(k*k)+1):

            choices=[]
            for j in range(1,n):
                _,d,_=I[j-1]
                lim=isqrt(R[j][j]//s)
                choices.append([x for x in range(-lim,lim+1) if not (x*s)%m[j] and not (x-k*d*m[j])%3])
            for x in product(*choices):
                if (k+sum(i*d for i,(_,d,h) in zip(x,I)))%p:continue
                y=(k,)+x
                cost=[s*k*k]+[s*eprice(m[i],y[i],k*root[i][1]%3)//m[i] if fixed[i] else 0 for i in range(1,n)]
                if any(e>h for e,h in zip(cost,spare)):continue
                if s*k*k>R[0][0]:continue
                C=[[R[i][j]-s*y[i]*y[j] for j in range(n)]for i in range(n)]
                if not b.psd(C):continue
                # Cost into those groups which are fixed individually
                if k*k+sum(eprice(m[i],y[i],k*root[i][1]%3) for i in range(1,n) if fixed[i])>36:continue
                P.append((s,y,cost,C))

    def witness(s):
        return r<=32 or bool(eligible(r,s,16))
    must=any(k%2 for u,d,k in I)
    f=sum(u*e for u,e in zip(m,fixed))
    def rec(start,B,F,G,extra):
        if B:
            size=sum(m)+sum(s for s,w in B)+(extra[0] if extra else 0)
            padding=(-size)%3
            if size+padding+f<=42 and padding<=min(G):
                for proof in fit(p,r,root,B,extra):
                    yield B,extra,proof
        for j in range(start,len(P)):
            s,y,c,C=P[j]
            if not witness(s) or any(v>w for v,w in zip(c,G)):continue
            D=[[F[i][h]-s*y[i]*y[h] for h in range(n)] for i in range(n)]
            if b.psd(D):yield from rec(j,B+[(s,y)],D,[x-h for x,h in zip(G,c)],extra)
    if must:
        for s,y,c,C in P:
            yield from rec(0,[],C,[v-w for v,w in zip(spare,c)],(s,y))
    else:
        yield from rec(0,[],R,spare,None)


@lru_cache(None)
def residues(p,r,s,k):
    return {z*2**a*pow(p,h,r)%r
            for a in range(1,5) if (r<=2**(a+1) or eligible(r,s,2**a))
            for h in range(1,2*r+1) for z in (-1,1)
            if (z*2**a*pow(p,h,3)-k)%3==0}

def fit(p,r,root,B,extra):
    """Test the second prime, keeping every inconclusive case."""
    q=len(B)
    if q>6:
        yield None
        return

    R=[residues(p,r,s,y[0])for s,y in B]
    m=[u for u,d,k in root]
    A=[([s*y[i]//u%r for s,y in B],-k%r)for i,(u,d,k) in enumerate(root) if i]
    # A division is exact by construction
    # Enumerate coefficient tuples only after reducing the linear system
    pivot=[]
    for j in range(q):
        h=len(pivot)
        i=next((i for i in range(h,len(A))if A[i][0][j]),None)
        if i is None:continue
        A[h],A[i]=A[i],A[h]
        v,z=A[h]
        k=pow(v[j],-1,r)
        v,z=A[h]=([x*k%r for x in v],z*k%r)
        for i,(w,c) in enumerate(A):
            if i==h:continue
            A[i]=[ (x-w[j]*y)%r for x,y in zip(w,v)],(c-w[j]*z)%r
        pivot.append(j)
    if any(z for v,z in A[len(pivot):]):return
    other=[i for i in range(q)if i not in pivot]
    if prod(len(R[i])for i in other)>200000:
        yield 'cap'
        return
    ds=[0]*q
    for x in product(*(R[i]for i in other)):
        for i,d in zip(other,x):ds[i]=d
        for j,(v,z) in zip(pivot,A):
            ds[j]=(z-sum(ds[i]*v[i]for i in other))%r
        if any(ds[j] not in R[j] for j in pivot):continue
        lam=(root[0][2]+sum(s*y[0]*d for (s,y),d in zip(B,ds)))%r

        if all(resrow(r,m,B,w,d*lam%r,ds) for w,d in zip(B,ds)) and (not extra or resrow(r,m,B,extra,0,ds)):
            yield tuple(ds)
            return


def resrow(r,m,B,w,x,ds):
    s,bt=w
    den=lcm(s,*m,*(t for t,eta in B))
    room=36*den//s-sum(z*z*(den//u) for z,u in zip(bt,m))
    if room<0:return False
    R={bt[0]%r:room}
    for (t,eta),d in zip(B,ds):
        new={}
        for i,u in R.items():
            n=isqrt(u*t//den)
            h=t//gcd(t,s)
            for z in range(-(n//h)*h,n+1,h):
                if (z-t*bt[0]*eta[0])%3:continue
                j=(i+z*d)%r
                new[j]=max(new.get(j,-1),u-z*z*(den//t))
        R=new
    return x in R


L=[5,7,11,13,17,19,23,29,31,37,41,43,53,61,67,71,73,79,89,97,101,109,113,127,131,151,157,181,193]
@lru_cache(None)
def minR(r):
 return min([1] if r<=32 else [n for n in range(1,13) if n!=11 and (r-1)%n==0 and r<=16*n+1])
def remains(p,r):
 assert p!=r and p>32
 degrees=sorted((x*y,min(x,y))for x,y in product((2,4,8,16),(r,r*r)))
 cap=dict(degrees)
 for I in b.orbits(p,degrees):
    t=sum(m for m,d,k in I)
    if t+1+minR(r)>36:continue
    sizes=[eligible(p,m,cap[d]) for m,d,k in I]
    if not all(sizes):continue
    must=any(k%2 for m,d,k in I)
    f=sum(m for (m,d,k),w in zip(I,sizes) if w==[1])
    if f+t+2+minR(r)+int(must)>42:continue
    room=36-sum(m*k*k for m,d,k in I)-minR(r)-int(must)

    for a in (1,-2,4,-5):
        if a*a>room:continue
        for T in b.restricted(p,I,a):
            if next(outer(p,I,a,T,r,cap),None) is not None:
                return True
 return False

def profiles(p,a,t):
    T=t*(t+1)
    """Low p-inertia orbits. Each item is (degree, size, G_ii, G_i0)."""
    options = []
    for x,y in product((2,4,8,16),(3,9)):
        d,g=x*y,min(x,y)
        for n in range(2, T):
            if (p-1) % n or n*g < p-1:
                continue
            for u in range(1, T//n+1):
                if (u-a*d*d) % t or n*u >= T:
                    continue
                limit = isqrt(min(T*u-n*u*u, a*(T-a)//n))
                for k in range(-limit, limit+1):
                    if a*u < k*k or (a*u == k*k and (a*d-k)%(t*t)):
                        continue
                    if (k-a*d) % t == 0:
                        options.append((d, n, u, k))

    def rec(rows, start, room):
        yield rows
        for j in range(start, len(options)):
            d, n, u, k = options[j]
            if n*k*k > room:
                continue
            more = rows+[options[j]]
            M = sum(s for e, s, v, h in more)
            if all(h*h+M+s*(v*v-1) <= T*v for e, s, v, h in more):
                yield from rec(more, j, room-n*k*k)

    yield from rec([], 0, a*(T-a))


def compatible(a,I,p,t):
    T=t*(t+1)
    if not I:
        raise AssertionError

    for i, (d, n, u, k) in enumerate(I):
        if T*u < k*k+n*u*u:
            return False
        rows = {(k+n*u*d, T*u-k*k-n*u*u)}
        others = [(e, m) for e, m, b, l in I[:i]+I[i+1:]]

        for e, m in others:
            nxt = set()
            for residue, room in rows:
                limit = isqrt(room//m)
                for y in range(-limit, limit+1):
                    if (y-a*d*e) % t or y == 0:
                        continue
                    nxt.add((residue+m*y*e, room-m*y*y))
            rows = nxt
        if not any(residue % p == 0 for residue, room in rows):
            return False
    return True




def disjoint(p,r):
    if not (r==5 and p>61 or r==7 and p>126):return False
    for a in range(1,r*(r+1)):
        if a%r==0:continue
        for I in profiles(p,a,r):
            if not I:continue
            if (a+sum(n*d*k for d,n,u,k in I))%p:continue
            if compatible(a,I,p,r):
                return False
    return True


def verify():
    if not __debug__:raise RuntimeError("Enable Python assertions.")
    assert L==[p for p in range(5,194) if b.prime(p) and
          (p<=32 or any(1<n<=12 and n!=11 and not (p-1)%n and p-1<=16*n for n in range(2,13)))]
    for p in reversed(L):
        if p<37:break
        B=[r for r in L if r!=p and remains(p,r)]
        E=[r for r in B if not disjoint(p,r)]
        print(p,len(L)-1,len(B),len(E),*E,flush=True)
if __name__=='__main__':verify()
