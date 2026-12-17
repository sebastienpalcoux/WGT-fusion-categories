"""Saturated prime parts and signed power equations in four primes."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, prod


def modulus(primes, n):
    G=gcd(*(p**n-1 for p in primes))
    T=[]
    for p in primes:
        t=0
        v=gcd(*(q**n-1 for q in primes if q!=p))
        while v%p==0:
            v//=p
            t+=1
        T.append(t)
    L=G*prod(p**t for p,t in zip(primes,T))
    assert all(t>=1 and pow(p,t+n,L)==pow(p,t,L) for p,t in zip(primes,T))
    return L,T


def records(primes, n, d, oldL, U, previous):
    L,T=modulus(primes,n)
    assert n%d==0 and L%oldL==0
    assert all(t>=u for t,u in zip(T,U))
    Q=primes[1:]
    powers=[[pow(p,e,L) for e in range(n+max(t,3))] for p,t in zip(primes,T)]

    def terms(p, even, earlier):
        ranges=[]
        for i,q in enumerate(primes):
            if (not i and not even) or p==q:
                ranges.append((0,))
                continue
            start=3 if not even else 1
            lo=max(T[i],start)
            if earlier is None:
                step=2 if not even and q!=3 else 1
                ranges.append(range(start,n+lo,step))
            else:
                a=earlier[i+1]
                if a<U[i]:
                    ranges.append((a,))
                else:
                    ranges.append(range(a,n+lo,d))
        for i,j,h,k in product(*ranges):
            value=powers[0][i]*powers[1][j]*powers[2][h]*powers[3][k]%L
            for s in ((earlier[0],) if earlier else (-1,1)):
                if (1+s*value)%p==0:
                    yield s*value%L,(s,i,j,h,k)

    def match(earlier):
        if earlier is None:
            old=[None]*3
            pairs=((),(0,1),(0,2),(1,2))
            extra={i:None for i in range(3)}
        else:
            pair,old=earlier
            pairs=(pair,)
            extra=dict(zip(pair,old[3:]))
        odds=[list(terms(p,False,y)) for p,y in zip(Q,old)]
        odd5,oddq=defaultdict(list),defaultdict(list)
        for u in odds[1]:
            odd5[u[1][4]].append(u)
        for u in odds[2]:
            oddq[u[1][3]].append(u)
        even={}
        for i,w in extra.items():
            D=defaultdict(list)
            for u,shape in terms(Q[i],True,w):
                D[2*u%L].append((u,shape))
            even[i]=D
        for a,x in odds[0]:
            for (b,y),(c,z) in product(odd5[x[4]],oddq[x[3]]):
                total=1+a+b+c
                if () in pairs and total%L==0:
                    yield (),(x,y,z)
                row=(a,b,c)
                for pair in pairs:
                    if not pair:
                        continue
                    r,s=pair
                    e=even[r].get((2*row[r]-total)%L)
                    if not e:
                        continue
                    f=even[s].get((2*row[s]-total)%L)
                    if not f:
                        continue
                    for (A,X),(B,Y) in product(e,f):
                        if (A-B-row[r]+row[s])%L==0:
                            yield pair,(x,y,z,X,Y)

    result={item for earlier in previous for item in match(earlier)}
    return n,L,T,result


def verify():
    for q,steps in [(7,(36,180,1260)),(11,(60,660))]:
        case=(1,1,[0]*4,[None])
        counts=[]
        for n in steps:
            case=records((2,3,5,q),n,*case)
            c=Counter(pair for pair,shape in case[-1])
            counts.append(tuple(c[k] for k in ((),(0,1),(0,2),(1,2))))
        assert counts==([(0,13,14,205),(0,0,1,0),(0,0,0,0)] if q==7 else [(1,0,0,4),(0,0,0,0)])
        print("Two single isolated primes",q,counts)
        assert not case[-1]


if __name__=='__main__':
    verify()
