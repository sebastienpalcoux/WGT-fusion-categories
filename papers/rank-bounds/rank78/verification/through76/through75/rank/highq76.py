"""Exact H5 denominator cutoffs on the S={2,3,5,7,17 or 19} profiles."""
from collections import defaultdict
from itertools import combinations,product
from functools import cache
from math import gcd
from higher import ordinary,k
from pairs import exponent_pairs
from more import period
from fractions import Fraction as F

@cache
def lifted(q):
    n=48 if q==17 else 36
    L=period(n)
    P=(5,7,q)
    powers=defaultdict(set)
    for (a,b),c in product(exponent_pairs(n),(1,7,q,7*q)):
        factors=[2**a,3**b,gcd(c,7),gcd(c,q)]
        if sum(h!=1 for h in factors)<2:
            continue
        d=2**a*3**b*c
        if any(d%p and (2*d<=p*max(factors) or abs(k(d,p))>(1 if p<=7 else 3 if p==17 else 4)) for p in P):
            continue
        powers[d%L].add((a,b,c))
    rows=[]
    for v in ordinary(q,n):
        if not all(d in powers for d in v):continue
        if any(2*gcd(x,y,L)<=p for x,y in combinations(v,2) for p in P if x%p and y%p):continue
        rows.append(v)
    assert len(rows)==(9 if q==17 else 6)
    keep=[v for v in rows if len(set(v))<4 or not sum(k(d,5) for d in v)]
    C=35*q
    ab=[(a,b) for a,b,e in product(range(n),range(n),(-1,1)) if all((2**a*3**b*(C//p)+e)%p==0 for p in P)]
    assert all((pow(2,n,p),pow(3,n,p))==(1,1) for p in P)
    return n,ab,[[powers[d] for d in v] for v in keep]

def repeated19(rows):
    q,n=19,36
    L=period(n)
    assert 16*(2**n-1)%L==0 and 27*(3**n-1)%L==0
    H=set()
    for v in rows:
        assert all(len(x)==1 for x in v)
        D=[2**a*3**b*c%L for X in v for a,b,c in X]
        assert len(set(D))==4
        h,=(x for x in D if x%7)
        H.add(h)
    assert H=={29184%L,9234%L,34012224%L}
    pool=[]
    for (a,b),c in product(exponent_pairs(n),(5,95)):
        if a and a%6!=5:continue
        if not a and c!=95:continue
        d=2**a*3**b*c
        if abs(k(d,7))!=1 or abs(k(d,19))>4:continue
        if d%19 and 2*d<=19*max(2**a,3**b,5):continue
        if 2*d<=7*max(2**a,3**b,5,19 if c==95 else 1):continue
        pool.append((a,d%L,k(d,7)*d%L))
    for h in sorted(H):
        A=[x for a,d,x in pool if a and gcd(h,d,L)>3]
        B=[x for a,d,x in pool if not a and gcd(h,d,L)>3]
        assert (len(A),len(B))==(102,13)
        R={(1-h*k(h,7)-2*x)%L for x in A}
        S={(2*z+y)%L for z in A for y in B}
        assert R.isdisjoint(S)

def verify():
    for q in [17,19]:
        n,pairs,rows=lifted(q)
        assert (len(pairs),len(rows))==((12,7) if q==17 else (6,3))
        assert all(i%2==0 and j>=4 for i,j in pairs)
        if q==19:
            assert all(i%6==0 and j>=5 for i,j in pairs)
            repeated19(rows)
        else:
            assert all(i!=6 or j>=12 for i,j in pairs)
        for v in rows:
            for X in v:
                assert all(a>0 or c%q==0 for a,b,c in X)
                assert all(c%7==0 or a>0 for a,b,c in X)
                assert all(c%q==0 or b>0 for a,b,c in X)
        B={2**((i-a)%n)*3**((j-b)%n)*(35*q//c)
           for i,j in pairs for v in rows for X in v for a,b,c in X}
        assert (len(B),min(B))==((180,595) if q==17 else (66,320))
        print('Three packets, q',q,'quartets',len(rows),'bounds',len(B),'minimum',min(B))
    w=F(1,64)
    c=lambda d:w-F(1,d*d)
    R=lambda q:F(1,10**8)+F(2,16)+F(1,5)+F(1,7)+F(1,q)+(60-q)*w-1
    assert F(1,(2**6*3**4*595)**2)<F(1,10**8)
    assert F(2,42)>F(2,56)+F(1,448)+F(1,595)+F(1,10000)
    e=lambda t:2*w-F(1,36)-F(1,4*t*t)
    high=lambda t:min(4*c(16),2*c(16)+min(4*e(t),2*c(t),c(t)+2*e(t)))
    assert high(729)>F('0.03732') and high(27)>F('0.03595')
    extra=2*(c(6)+c(34*3**4))
    assert extra<c(17*3**4)
    assert 4*c(595)+c(42)+3*c(56)+c(448)+c(1088)+extra+F('0.03732')-R(17)>F('0.00041784')
    assert 4*c(320)+5*c(42)+c(1216)+2*c(6)+F('0.03595')-R(19)>F('0.00390')
    print('Two companion pairs at seven, q 19   3 cases   survivors 0')
    print('Three packets at ranks through 75   both inequalities verified')

if __name__=='__main__':
    verify()
