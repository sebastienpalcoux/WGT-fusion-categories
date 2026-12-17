"""Odd signs with one sparse prime and two packets in support of size five."""
from collections import defaultdict
from itertools import product
from math import gcd, prod
from pairs import centered


def modulus(p,n):
    bases = (2,3,p)

    def valuation(m,q):
        a = 0
        while m%q==0:
            m //= q
            a += 1
        return a

    h = {q:min(valuation(t**n-1,q) for t in bases if t!=q) for q in bases}
    L = prod(q**a for q,a in h.items())*gcd(*(q**n-1 for q in bases))
    assert all(pow(q,h[q],L)==pow(q,n+h[q],L) for q in bases)
    return L,h


def initial(p,j,n):
    L,h = modulus(p,n)
    assert L%(35*p)==0 and h[p]==1
    C = [s*c for c in (1,5,7,35) for s in (-1,1)]

    def valid(x):
        return abs(centered(x,5))<=1 and abs(centered(j*x,7))<=2

    def coeff(x):
        return centered(-x,5),centered(-j*x,7)

    A = [pow(2,t,L) for t in range(h[2]+n)]
    B = [pow(3,t,L) for t in range(h[3]+n)]
    even = defaultdict(lambda:defaultdict(list))
    for i,t,c in product(range(1,len(A)),range(1,len(B)),C[2:]):
        z = A[i]*B[t]*c%L
        if (2*z+1)%p or not valid(z):
            continue
        if (i<h[2] and 2*(2**i)*abs(c)<=p*p) or (t<h[3] and 2*(3**t)*abs(c)<=p*p):
            continue
        a,b = coeff(z)
        even[1-2*a,j-2*b][(-1-2*z)%L].append((i,t,c))

    rows = []
    for e in range(1,n+1):
        g,P = pow(p,e,L),pow(p,2*e+1,L)
        first = [(c,P*c%L) for c in C[2:] if valid(P*c)]
        second,third = defaultdict(list),defaultdict(list)
        for u,c in product(range(len(B)),C):
            z = B[u]*c%L
            if u and 2*abs(c)>p and centered(z,p)**2<=p+1 and valid(z*g):
                second[coeff(z*g)].append((u,c,z*g%L))
                third[coeff(z*g)].append((1,u,c,z*g%L))
            if valid(z*P):
                third[coeff(z*P)].append((0,u,c,z*P%L))

        for c,x in first:
            a,b = coeff(x)
            for (f,d),Y in second.items():
                for (s,t),Z in third.items():
                    if (a+f+s)%2==0 or not any((b,d,t)):
                        continue
                    table = even.get((a+f+s,b+d+t))
                    if not table:
                        continue
                    for (u,c1,y),(flag,v,c2,z) in product(Y,Z):
                        for i,w,r in table.get((x+y+z)%L,()):
                            if gcd(c,r)==1 or (not v and gcd(c2,r)==1):
                                continue
                            rows.append((e,c,u,c1,flag,v,c2,i,w,r))
    return rows


def lift(p,n,N,rows):
    L,h = modulus(p,n)
    U,H = modulus(p,N)
    assert N%n==U%L==0 and all(H[t]>=h[t] for t in H)

    def options(t,k):
        if k<h[t]:
            return [k]
        return range(k,N+H[t],n)

    A = [pow(2,t,U) for t in range(H[2]+N)]
    B = [pow(3,t,U) for t in range(H[3]+N)]
    out = []
    for e,c,u,c1,flag,v,c2,i,w,r in rows:
        V = options(3,v)
        T = options(3,u)
        if H[p]>=2:
            T = [t for t in T if centered(c1*B[t],p*p)**2<=p+1]
            if flag:
                V = [t for t in V if centered(c2*B[t],p*p)**2<=p+1]
        sums = defaultdict(list)
        for i1,w1 in product(options(2,i),options(3,w)):
            sums[-2*r*A[i1]*B[w1]%U].append((i1,w1))
        for e1 in options(p,e):
            g,P = pow(p,e1,U),pow(p,2*e1+1,U)
            z = (g if flag else P)*c2
            x = (1+c*P)%U
            for u1,v1 in product(T,V):
                key = (x+g*c1*B[u1]+z*B[v1])%U
                for i1,w1 in sums.get(key,()):
                    out.append((e1,c,u1,c1,flag,v1,c2,i1,w1,r))
    return out


def verify():
    for p,j,n,N in ((13,1,36,180),(17,2,48,240)):
        rows = initial(p,j,n)
        bigger = lift(p,n,N,rows)
        assert (len(rows),len(bigger))==((120,2) if p==13 else (15816,0))
        if p==13:
            assert not lift(p,N,13*N,bigger)
        print("Sparse %d   first %d   second %d   final 0"%(p,len(rows),len(bigger)))
    # Index one at 5 and 11, and a single primitive phase label at 13.
    alphas = {a for a,b,c,s in product(range(60),range(60),range(1,61,2),(-1,1))
              if (2**a*3**b*55+s)%13==0 and (2**a*3**b*13**c*5+s)%11==0
              and (2**a*3**b*13**c*11+s)%5==0}
    assert alphas==set(range(2,60,4))


if __name__=="__main__":
    verify()
