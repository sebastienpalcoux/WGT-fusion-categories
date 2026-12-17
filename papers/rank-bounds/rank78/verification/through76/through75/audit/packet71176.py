"""On four primes with six fours, a packet at 7 or 11 is impossible.

Theorem sq:sevenfusion76 handles (7,3,5) separately.
"""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd,lcm,prod
from fusion713 import candidates,moments,PAIR
from sevenfusion76 import val


def supports():
    for p in (7,11):
        primes=[q for q in range(3,2*p,2) if q!=p and all(q%d for d in range(2,q))]
        for q,r in combinations(primes,2):
            if (p,q,r)!=(7,3,5):
                yield p,q,r


def powers(base,n,h,R):
    assert h>=1 and pow(base,n+h,R)==pow(base,h,R)
    return [(i,pow(base,i,R)) for i in range(1,n+h)]


def four(p,q,r):
    n=180 if (p,q,r)==(11,3,5) else lcm(60,q-1,r-1)
    U,V,W=2**n-1,q**n-1,r**n-1
    A=val(gcd(V,W),2)
    B=val(gcd(U,W),q)
    C=val(gcd(U,V),r)
    R=2**A*q**B*r**C*gcd(U,V,W)
    L=p*q*r
    assert R%L==0
    H=[v for _,v in powers(2,n,A,R)]
    Q=[v for _,v in powers(q,n,B,R)]
    P=[v for _,v in powers(r,n,C,R)]

    def pairs(omit,values):
        # Index odd and even terms by their common residue modulo pqr.
        odd={e*p*x%R for x,e in product(values,(-1,1)) if (1+e*p*x)%omit==0}
        by=defaultdict(list)
        for y in odd:
            by[y%L].append(y)
        even={e*p*u*x%R for u,x,e in product(H,values,(-1,1))
              if (1+e*p*u*x)%omit==0}
        for z in even:
            for y in by.get(z%L,()):
                yield (y-z)%R,y

    left=defaultdict(list)
    for t,y in pairs(q,P):
        left[t].append(y)
    ap={e*x*z%R for x,z,e in product(Q,P,(-1,1)) if (1+e*x*z)%p==0}
    T=set()
    for t,z in pairs(r,Q):
        for y in left.get(t,()):
            if (2*t-1-y-z)%R in ap:
                T.add((t,y,z))
    if not T:
        return R,[]
    target={(t-1-y-z)%R for t,y,z in T}
    found=set()
    for a,b,c in product(H,Q,P):
        d=a*b*c%R
        if d in target:
            found.add(d)
        if -d%R in target:
            found.add(-d%R)
    return R,sorted(tuple((x+R//2)%R-R//2 for x in row)
                    for row in T for t,y,z in (row,) if (t-1-y-z)%R in found)


def eight(p,q,r):
    n=540 if (p,q,r) in ((11,3,5),(11,3,7)) else lcm(60,q-1,r-1)
    V,W=q**n-1,r**n-1
    A=val(W,q)
    B=val(V,r)
    R=q**A*r**B*gcd(V,W)
    assert R%(p*q*r)==0
    Q=powers(q,n,A,R)
    P=powers(r,n,B,R)
    out=set()
    for e,f,g in ((1,-1,-1),(-1,1,-1),(-1,-1,1)):
        L=defaultdict(list)
        for (x,a),(y,b) in product(Q,P):
            if (g*a*b+1)%p:
                continue
            if (x<A and 2*q**x<=p) or (y<B and 2*r**y<=p):
                continue
            L[g*a*b%R].append((x,y))
        for (v,c),(u,d) in product(P,Q):
            if (e*p*c+1)%q or (f*p*d+1)%r:
                continue
            if (v<B and 2*r**v<=q) or (u<A and 2*q**u<=r):
                continue
            for x,y in L.get((-1-e*p*c-f*p*d)%R,()):
                out.add((e,f,g,v,u,x,y))
    return A,B,sorted(out)


def table():
    t=(539,-99,-441)
    base=lcm(*t,8)
    assert base==38808
    stats=[prod(gcd(t[i],t[j])-1 for i,j in PAIR)]
    keep=list(candidates(t))
    stats.append(len(keep))
    for k in (2,3,4):
        keep=[Q for Q in keep if all(z>=0 and z%(2*base)==0 for z in moments(t,Q,k))]
        stats.append(len(keep))
    final=[]
    for Q in keep:
        U=gcd(*moments(t,Q,2),*moments(t,Q,3))//2
        assert U>0 and U%base==0
        M=base
        while M<=U:
            N=M
            while N<=U:
                W=N
                while W<=U:
                    for j in (1,2):
                        if U%W==0 and j*(W//11)%11 in (1,10):
                            final.append((W,j))
                    W*=7
                N*=3
            M*=2
    print('Character choices',*stats,final)
    assert stats[1:]==[640,9,5,4] and final==[(77616,2)]


def proper():
    d=[2**a*3**b*7**c for a,b,c in product(range(1,5),range(3),range(3))
       if b+c and 2**a*3**b*7**c<77616//11]
    def k(x):
        return (-2*x+5)%11-5
    fixed=[x for x in d if abs(k(x))==2 and gcd(x,441)>5]
    moving=[x for x in d if abs(k(x))==1 and gcd(x,441)>5]
    print('Proper even choices',sorted(fixed),sorted(moving))
    for count in (1,3):
        for more,u in product(combinations_with_replacement(fixed,4-count),moving):
            full=[441]*count+list(more)+[u,u]
            if gcd(*full)!=1 or sum(k(x)*x for x in full)!=2:
                continue
            assert any(gcd(x,y)<=5 for x,y in combinations(full,2) if x!=y)


def verify():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    cases=list(supports())
    assert len(cases)==20
    fourrows={}
    eightrows={}
    for p,q,r in cases:
        R,rows=four(p,q,r)
        if rows:
            fourrows[p,q,r]=rows
            print('Four odd labels',p,q,r,'modulus',R,rows)
            for t,y,z in rows:
                x=2*t-1-y-z
                # Either the 3-part of a_r is 3 and 2*3<r, or
                # the 5-part of a_p is 5 and 2*5<p, or
                # v_3(a_r)=2<v_3(a_p) contradicts the trace.
                if z%3==0 and z%9 and r>6 and R%9==0 and q==3:
                    continue
                if x%5==0 and x%25 and p>10 and R%25==0 and 5 in (q,r):
                    continue
                assert q==3 and z%9==0 and z%27 and x%27==R%27==0
        A,B,rows=eight(p,q,r)
        if rows:
            eightrows[p,q,r]=rows
            print('Eight odd labels',p,q,r,'thresholds',A,B,rows)
            for e,f,g,v,u,x,y in rows:
                assert u<A and x<A
                h=val(abs(1+f*p*q**u),r)
                assert min(v,y)>=h and max(v,y)<(540+B)
                if min(v,y)>h:
                    assert (p,q,r)==(11,3,5)
                else:
                    # Here enforce that at least one exponent equals h.
                    assert (p,q,r)==(11,3,7) and v==y==h
                    assert (1+f*p*q**u)%r**(h+1)!=0
                    # If only one exponent is h, the other term is determined.
                    assert -1-f*p*q**u-e*p*r**h==g*q**x*r**h
                    assert -1-f*p*q**u-g*q**x*r**h==e*p*r**h
    assert fourrows=={(7,3,11):[(-231,-847,21)],
                      (11,3,5):[(-495,-55,-891),(2475,6875,99)],
                      (11,5,7):[(1155,539,55)]}
    assert eightrows=={(11,3,5):[(-1,1,-1,541,2,2,541)],
                       (11,3,7):[(1,-1,-1,2,2,2,2)]}
    table()
    proper()
    print('No packet at seven or eleven, with (7,3,5) checked in sevenfusion76.')


if __name__=='__main__':
    verify()

