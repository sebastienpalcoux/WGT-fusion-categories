"""Tests of symbolic families at up to three exact squares, fam:raypairs.
Run Python 3.10+ without -O alongside odd_square.py and multiproject.py.
No absolute bound on the dimension is used.
"""
from collections import Counter
from itertools import product
from math import gcd,prod
from multiproject import divisors,proper,check,necessary_intersections,freeprimes,choices,valuation

if not __debug__:
    raise RuntimeError('Assertions are required.')

INF=float('inf')


def applies(F):
    """F contains the exponents of Delta, or their upper endpoints.
    Exponent two at an odd prime denotes an exact square.
    """
    if set(F)=={2,3,5,7}:
        if min(F[5],F[7])==2 and max(F[5],F[7])<=5 and (F[2]<=11 or F[3]<=7):
            return True
    for r in (11,13):
        if set(F)=={2,3,5,7,r} and F[7]<=3 and F[r]==2:
            if F[2]<=7 and F[3]<=5:return True
            if r==11 and F[2]<=5 and F[5]<=5:return True
    if set(F)=={2,3,5,7,11} and F[11]==2:
        if F[2]<=7 and F[3]<=5 and F[5]<=3:return True
        if F[2]<=8 and F[5]==F[7]==2:return True
    return False


def records(p,N,t,pos):
    # Keep every record, without stopping at a minimum for t.
    for j in divisors(p-1):
        if j>p-3:continue
        for row in proper(N,p,j):
            check(row)
            if not necessary_intersections(N,row) or t not in freeprimes(N,row):continue
            cap=max(valuation(d,t) for d,*_ in row[-1])
            maxD=max(d for d,*_ in row[-1])
            a0=max(cap+2,3)
            while t**a0<=max(N,1+(p-j)*maxD):a0+=1
            for B,E in choices(N,pos,row,t):
                a=valuation(B,t)
                lo=max(2+2*(t==2),2*cap,2*a+(E[t]>2*a))
                hi=2*a if E[t]==2*a and a<a0 else INF
                yield lo,hi,j,tuple(row[-1]),B,E


def moment(p,terms,B,X):
    d0,h0,k0,m0=X
    assert sum(d==d0 for d,h,k,m in terms)==m0==1
    assert all(h==k and m==1 and abs(h)==1 for d,h,k,m in terms)
    hplus=sum(h*d for d,h,k,m in terms if h>0)
    assert hplus==1+sum(-h*d for d,h,k,m in terms if h<0)
    wA=(d0+h0)//p
    assert p*wA==d0+h0
    lim=hplus*((2*d0-1)//p)//B
    assert d0*d0<(p-1)*B
    eps=-1 if B%p==1 else 1
    assert (eps*B+1)%p==0
    L=[]
    for i,(d,h,k,m) in enumerate(terms):
        g=gcd(d,d0)
        L.append([(h*d*w,h*d*w*w,h*k*w,(i,w)) for a in range(1,(2*g-1)//p+1)
                  for w in (a*d0//g,)])
    left=[]
    right=[]
    for z in sorted(L,key=len,reverse=True):
        (left if prod(map(len,left))<=prod(map(len,right)) else right).append(z)
    def sums(S):
        for v in product(*S):
            a,b,c,d=zip(*v)
            yield sum(a),sum(b),sum(c),d
    keep={}
    for a,b,c,d in sums(left):
        keep.setdefault((a,b),[]).append((c,d))
    matches=0
    out=[]
    for a,b,c,d in sums(right):
        for lam in range(-lim,lim+1):
            wF=wA-eps*lam
            if not 0<p*wF<2*d0:continue
            s=lam*B-a
            v=(2*wA*lam-eps*lam**2)*B-b
            for e,f in keep.get((s,v),()):
                matches+=1
                m=p*wA+eps*lam-c-e
                if not m%p and p*max(0,h0)<=m and (p-1)*m<=p*(d0+h0):
                    out.append((tuple(w for i,w in sorted(d+f)),lam))
    return prod(map(len,L)),lim,matches,out


def single(p,N,t):
    tab={}
    for pos in (False,True):
        for lo,hi,j,terms,B,E in records(p,N,t,pos):
            assert j==1
            tab.setdefault(terms,set()).add(B)
    print('single',p,N,t,'profiles',len(tab))
    for terms,bounds in sorted(tab.items()):
        mults=Counter(d for d,h,k,m in terms)
        X=min(u for u in terms if mults[u[0]]==1)
        # All lifts with a >= a0 multiply the tested B by powers of t^(p-1).
        # For lim=0 a larger B leaves these moment tests unchanged.
        # At the single nonzero lim the first increase already gives lim=0.
        small=min(bounds)
        tests=[small]
        mult=pow(t,p-1)
        if sum(h*d for d,h,k,m in terms if h>0)*((2*X[0]-1)//p)>=small:
            threshold=min(B for B in bounds if B>small)
            assert threshold<=small*mult
            tests.append(threshold)
        summary=[]
        for B in tests:
            size,lim,matches,before=moment(p,terms,B,X)
            summary.append((B,size,lim,matches,len(before)))
            for w,lam in before:
                assert lam==0
                d0=X[0]
                numerator=d0**3-sum(d*h*(d0-p*a)**3 for (d,h,k,m),a in zip(terms,w))
                assert max(valuation(d,3) for d,h,k,m in terms)>=3
                assert numerator%27!=0
                print('cubic',w,numerator)
        assert summary[-1][2]==0
        print('row',tuple(d*h for d,h,k,m in terms),summary)


def sets(p,w,t,L,pos):
    out=set()
    for lo,hi,j,terms,B,E in records(p,L*w,t,pos):
        # At 11 and 13 the smaller square prime is forced to have
        # full exponent two, even though its cap also permits three.
        if p>=11:assert E[w]==2 and valuation(B,w)==1
        if B%w:
            out.add((lo,hi,(),j))
            continue
        for n in range(1,1<<len(terms)):
            sub=[terms[i]for i in range(len(terms))if n>>i&1]
            if any(d%w==0 for d,h,k,m in sub):continue
            if sum(h*d for d,h,k,m in sub)%w!=1:continue
            X=tuple(sorted(d for d,h,k,m in sub for _ in range(m)))
            out.add((lo,hi,X,j))
    return out


def double(q,r,t,L):
    for pos in (False,True):
        a=sets(q,r,t,L,pos)
        b=sets(r,q,t,L,pos)
        for x in a:
            for y in b:
                if max(x[0],y[0])>min(x[1],y[1]):continue
                assert x[2] and y[2] and x[2]!=y[2],(q,r,t,L,pos,x,y)
        print('double',q,r,t,L,'positive' if pos else 'ordinary',len(a),len(b),0)


def triple_records(p,pos):
    others=sorted({5,7,11}-{p})
    N=16*prod(others)
    result=set()
    for lo,hi,j,terms,B,E in records(p,N,3,pos):
        # e_2=8 follows from the records at 11.
        e=2*valuation(B,2)
        if p==11:assert e==8
        if e>8 or e==8 and E[2]>e or e<8 and E[2]==e:continue
        assert all(B%w==0 for w in others)
        opts=[]
        for w in others:
            choices=set()
            for n in range(1,1<<len(terms)):
                sub=[terms[i]for i in range(len(terms))if n>>i&1]
                if any(d%w==0 for d,h,k,m in sub):continue
                if sum(h*d for d,h,k,m in sub)%w!=1:continue
                X=tuple(sorted(d for d,h,k,m in sub for _ in range(m)))
                choices.add(X)
            opts.append(choices)
        for x,y in product(*opts):result.add((lo,hi,x,y,j))
    return sorted(result)
def triple(pos):
    a,b,c=(triple_records(p,pos) for p in (5,7,11))
    common=[(x,y,z) for x in a for y in b for z in c if max(x[0],y[0],z[0])<=min(x[1],y[1],z[1]) and x[2]==y[2] and x[3]==z[2] and y[3]==z[3]]
    assert not common
    print('triple','positive' if pos else 'ordinary',len(a),len(b),len(c),len(common))

if __name__=='__main__':
    for p,N,t in ((5,1323,2),(5,1568,3),(7,675,2),(7,800,3)):
        single(p,N,t)
    for q,r,t,L in ((7,11,5,72),(7,13,5,72),(7,11,3,100),(5,11,7,72)):
        double(q,r,t,L)
    for pos in (False,True):triple(pos)
