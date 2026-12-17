"""Exclusion of six fours and two packets on four primes of odd-prime sum at most 69."""
from itertools import combinations,product
from math import prod,gcd,lcm
from fusion713 import candidates,moments

def supports():
    odd=[p for p in range(3,70,2) if all(p%d for d in range(2,p))]
    for p,q in combinations(odd[1:],2):
        if q>=2*p:continue
        for r in odd:
            if r in (p,q) or p+q+r>69 or (p,q,r)==(5,7,3):continue
            for s in (-1,1):
                if (1+s*p*q)%r:continue
                if all(any((sign*u*pow(r,w,t)+1)%t==0
                           for sign,w in product((-1,1),range(t-1)))
                       for u,t in ((q,p),(p,q))):
                    yield p,q,r,s

def val(x,p):
    assert x
    a=0
    while not x%p:x//=p;a+=1
    return a

def signed_powers(x,a,period,mod):
    assert pow(x,a+period,mod)==pow(x,a,mod)
    return {s*pow(x,i,mod)%mod for i in range(1,a+period) for s in (-1,1)}

def four(p,q,r,s):
    n=lcm(12,p-1,q-1,r-1)
    A=val(r**n-1,2)
    B=val(2**n-1,r)
    L=2**(A-1)*r**B*gcd(2**n-1,r**n-1)
    assert L%(2*p*q*r)==0
    R=signed_powers(r,B,n,2*L)
    H=signed_powers(2,A-1,n,L)
    ap={q*x%(2*L) for x in R if (1+q*x)%p==0}
    aq={p*x%(2*L) for x in R if (1+p*x)%q==0}
    er={p*q*x%L for x in H if (1+p*q*x)%r==0}
    ar=s*p*q
    rows=[]
    for y,z in product(ap,aq):
        T=(1+ar+y+z)//2
        if (ar-T)%L in er:rows.append(((y-T)%L,(z-T)%L))
    if rows:
        E={x*y%L for x,y in product(H,R)}
        ep={q*x%L for x in E}
        eq={p*x%L for x in E}
        assert all(y not in ep or z not in eq for y,z in rows)
    return len(ap)*len(aq),len(rows)

def eight(p,q,r,s):
    u=-1-s*p*q
    ell=val(u,r)
    out=set()
    for c,b,sgn in product((p,q),range(1,ell+1),(-1,1)):
        x=c*sgn*r**b
        y=u-x
        e=(p*q)//c
        if not y or y%e:continue
        t=abs(y)//e
        if t==1 or r**val(t,r)!=t:continue
        if 2*r**b<=e or 2*t<=c:continue
        out.add((s*p*q,x,y) if c==q else (s*p*q,y,x))
    return out

def indices(p):
    return [j for j in range(1,(p-1)//3+1) if (p-1)%j==0]

def table(T,p,q,r):
    base=lcm(8*p*q*(9 if r==3 else r),*T)
    linear=list(candidates(T))
    quad=[Q for Q in linear if all(z>=0 and z%(2*base)==0 for z in moments(T,Q,2))]
    cubic=[Q for Q in quad if all(z>=0 and z%(2*base)==0 for z in moments(T,Q,3))]
    final=[]
    for Q in cubic:
        U=gcd(*moments(T,Q,2),*moments(T,Q,3))//2
        assert U and U%base==0
        x=base
        while x<=U:
            M=x
            while M<=U:
                if not U%M:
                    for j,k,s in product(indices(p),indices(q),(-1,1)):
                        if (j*(M//p)-s)%p or (k*(M//q)-s)%q:continue
                        last=tuple(3*sum(v)-2*(v[0]+v[i+1])+8*(1 if T[i]>0 else -1)
                                   for i,v in enumerate(Q))
                        final.append((M,j,k,s,last))
                M*=r
            x*=2
    assert len(final)<=1
    for M,j,k,s,last in final:
        for i,value in enumerate(last):
            if value<0:continue
            # The degree omitting p is in position 1 and the one omitting q in position 2.
            assert (i!=1 and 3*j*j>j*(p-j)) or (i!=2 and 3*k*k>k*(q-k))
    counts=(len(linear),len(quad),len(cubic),len(final))
    print('Eight odd labels',T,counts,final)
    return counts

def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    cases=list(supports())
    assert len(cases)==32
    rows=[four(*x) for x in cases]
    assert tuple(map(sum,zip(*rows)))==(78285,16)
    print('Four odd labels',len(cases),'supports and distinguished packets,',78285,'pairs,',16,'filtered, 0 survivors')
    results={}
    for p,q,r,s in cases:
        T=eight(p,q,r,s)
        if not T:continue
        t,=T
        results[t]=table(t,p,q,r)
    assert results=={(-35,119,-85):(96,5,3,1),
                     (-77,209,-133):(288,8,5,1),
                     (-187,527,-341):(1200,9,5,0),
                     (-589,1519,-931):(6480,14,8,0)}
    print('Two packets on four primes, no admissible case.')

if __name__=='__main__':verify()

