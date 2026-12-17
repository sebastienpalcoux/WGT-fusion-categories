"""Mixed five, index-one packets at seven and thirteen. First power."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product
from math import gcd, isqrt, lcm, prod

from mixed5 import quartets
from more import period
from pairs import centered


def modulus(n):
    h=(n&-n).bit_length()+1
    k=1
    while n%3**k==0:
        k+=1
    assert n==2**(h-2)*3**(k-1)*5
    if n>12960:
        primes=(p for i,j,r in product(range(h-1),range(k),range(2))
                for p in [2**i*3**j*5**r+1]
                if p>3 and all(p%f for f in range(2,isqrt(p)+1)))
        L=lcm(modulus(12960)[0],2**h,3**k,*primes)
    else:
        L=2**h*3**k*gcd(2**n-1,3**n-1)
    assert all(pow(p,u+n,L)==pow(p,u,L) for p,u in ((2,h),(3,k)))
    return L,(h,k)


def lifted():
    old=36
    cnt,rows=quartets(13,1,old)
    assert cnt == (38,1874,14,14)
    rows=[row for row in rows if sum((c%7!=0)for a,b,c in row)==1]
    L0,H0=period(old),(4,3)
    counts=[]
    for n in (360,720,1440,4320,12960,38880,*(77760*2**i for i in range(7))):
        L,H=modulus(n)
        assert L%L0==0 and n%old==0 and all(h>=g for g,h in zip(H0,H))

        def terms(r):
            a,b,c=r
            target=pow(2,a,L0)*pow(3,b,L0)*c%L0
            vals=([a] if a<g else range(a,n+h,old)
                  for a,g,h in zip(r,H0,H))
            T=defaultdict(list)
            for u,v in product(*vals):
                d=pow(2,u,L)*pow(3,v,L)*c%L
                if d%L0==target:
                    T[centered(-d,5)*d%L].append((u,v,c))
            return T

        new=set()
        for row in rows:
            T=[terms(r) for r in row]
            a,b,c,d=sorted(range(4),key=lambda i:len(T[i]))
            z=[0]*4
            for x,y,t in product(T[a],T[b],T[c]):
                u=(1-x-y-t)%L
                if u not in T[d]:
                    continue
                z[a],z[b],z[c],z[d]=x,y,t,u
                new.update(product(*(t[x] for t,x in zip(T,z))))
        rows=new
        old,L0,H0=n,L,H
        counts.append(len(rows))
    assert H==(14,6)
    print("lifts",counts)
    for row in sorted(rows):
        assert all(a<H[0] and b<H[1] for a,b,c in row)
        yield tuple(sorted(2**a*3**b*c for a,b,c in row))


def systems(row):
    counts=Counter(row)
    yield tuple((d,1) for d in row)
    if len(counts)<4:
        assert len(counts)==3
        yield tuple(counts.items())


def test(system):
    def values(a,b):
        r=prod(p for p in (7,13) if a%p and b%p)
        return range(r,(2*gcd(a,b)-1)//5+1,r)

    def size(order):
        return tuple(prod(len(values(d,e)) for e,m in order[i+1:])
                     for i,(d,m) in enumerate(order))

    order=min(permutations(system),key=size)
    D=[d for d,m in order]
    J=[d*m for d,m in order]
    A=[d*m*centered(-d,5) for d,m in order]
    assert sum(A)==1
    B=lcm(*D,2*9*7*13)
    n=len(D)
    W=[[0]*n for _ in range(n)]
    counts=Counter()
    survivors=[]

    def step(i):
        for vv in product(*(values(D[i],D[j]) for j in range(i+1,n))):
            for j,v in enumerate(vv,i+1):
                g=gcd(D[i],D[j])
                W[i][j]=J[i]//g*v
                W[j][i]=J[j]//g*v
            z=-sum(a*w for a,w in zip(A,W[i]))+A[i]*W[i][i]
            if z%A[i] or not 0<5*(z//A[i])<2*J[i]:
                continue
            W[i][i]=z//A[i]
            for s in range(i+1):
                b=-sum(a*x*y for a,x,y in zip(A,W[i],W[s]))
                if b%B or not 0<=b<=J[i]*J[s]//5:
                    break
            else:
                if i+1<n:
                    step(i+1)
                    continue
                G=0
                for k in (2,3,4):
                    for I in combinations_with_replacement(range(n),k):
                        d=prod(J[z] for z in I)
                        b=d-sum(a*prod(J[z]-5*W[z][s] for z in I)
                                for s,a in enumerate(A))
                        if b%(25*B) or not 0<=b<=5*d:
                            break
                        G=gcd(G,b//25)
                    else:
                        counts[k]+=1
                        continue
                    break
                else:
                    assert G and G%B==0
                    survivors.append((B,G//B))
                    for e in range(1,1+G//B):
                        if G%(e*B)==0 and e%5:
                            M=10*e*B
                            if e*B%5 in (1,4): assert all((M//7+t)%7 or (M//13+t)%13 for t in (-1,1))

    step(0)
    return counts,survivors


def verify():
    totals=Counter()
    result=[]
    for row in lifted():
        for system in systems(row):
            counts,survivors=test(system)
            totals.update(counts)
            result.extend(survivors)
    print("orders 2 to 4",[totals[k] for k in (2,3,4)])
    print("before packet congruences",sorted(result))
    assert sorted(result) == [(471744,t) for t in (1,1,1,1,25,400,2025,6400,15625,32400,60025,102400)]
    print("survivors 0")


if __name__=='__main__':
    verify()
