"""Three or more fours, doubled eleven and simple activity at seven."""
from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod,isqrt
from pairs import centered,exponent_pairs
from more import period
Q=(5,11)
C=55
P=343
R=isqrt(P+P//7-1)
def k(x,p):return centered(-x,p)
def valid(i,u,c,h,exact):
    parts=[p for p in Q if c%p==0]
    if i:parts.append(2**i)
    if u:parts.append(3**u)
    if h>1:parts.append(h)
    if len(parts)<2:return False
    d=prod(parts)
    if abs(k(d,5))>1 or abs(k(d,11)) not in (0,1,5):return False
    if any(2*d<=p*max(parts) for p in Q if d%p):return False
    if h<P:
        if (not i or not u) and 2*c*h<=49:return False
        if exact or (i<4 and u<3):
            if d<P-R or abs(k(d,P))>R or 2*d<=49*max(parts):return False
        elif h==7 and 7*abs(k(d//7,7))>R:return False
    return True
def oddtriple():
    odd=set()
    for u,c,h in product(range(28),[1,5,11,55],(1,7,P)):
        assert 3**28>(1+C*P)**2
        if 3**u>(1+C*P)**2 or not valid(0,u,c,h,True):continue
        x=3**u*c*h
        odd.update((-x,x))
    rows=set()
    for a,b in combinations_with_replacement(sorted(odd),2):
        c=-(1+a+b)
        if c<b or c not in odd:continue
        D=(a,b,c)
        if any(gcd(x,y)==1 for x,y in combinations(D,2)):continue
        if any(sum(k(x,p)**2 for x in D)>p-1 for p in (5,)):continue
        if sum(k(x,P)**2 for x in D)>P+P//7-1:continue
        rows.add(D)
    assert not rows
    return len(odd)
def test(n=60):
    L=period(n)
    H=16*27*55*7
    assert L%H==0
    odd=set();ev=set()
    for (i,u),c,h in product(exponent_pairs(n),[1,5,11,55],(1,7,P)):
        if not valid(i,u,c,h,False):continue
        d=2**i*3**u*c*h
        for x in (d,-d):
            (ev if i else odd).add(x%L)
    assert (len(odd),len(ev))==(532,38024)
    eq=set()
    for x in odd:
        for y in odd:
            if gcd(x,y,H)>1 and (abs(k(x,11))<=1 and abs(k(y,11))<=1 or (x+y)%L==0):
                eq.add((x-y)%L)
    count=0
    ev={x for x in ev if abs(k(x,11))<=1}
    assert len(ev)==31658
    for z in odd:
        if abs(k(z,11))>1:continue
        for e in ev:
            f=(-1-z-e)%L
            if f<e or f not in ev:continue
            count+=(e-f)%L in eq
    assert not count


def high():
    n=180
    L=16*27*7*gcd(*(x**n-1 for x in (2,3,7)))
    assert all(pow(r,h+n,L)==pow(r,h,L) for r,h in ((2,4),(3,3),(7,1)))
    rhs={(55*pow(7,z,L)+s)%L for z in range(5,n+5,2) for s in (1,-1)}
    for h in range(1,111):
        if gcd(h,6*385)!=1:
            continue
        for i in range(4,n+4):
            x=h*pow(2,i,L)*27%L
            for _ in range(n):
                assert x not in rhs
                x=3*x%L


def low():
    n=60
    L=16*27*gcd(2**n-1,3**n-1)
    assert L%(16*27*385)==0 and pow(3,n+3,L)==27
    opts=[]
    for i,u,c,h in product(range(6),range(n+3),(1,11),(1,7,P)):
        x=2**i*3**u*c*h
        if sum([i>0,u>0,c>1,h>1])<2:continue
        if any(2*x<=p*max(2**i,3**u,c,h) for p in Q if x%p):continue
        if h<P and 2*2**i*c*h<=49:continue
        if h<P and u<3 and (x<P-R or abs(centered(x,P))>R or 2*x<=49*max(2**i,3**u,c,h)):continue
        if h==7 and abs(centered(x//7,7))>2:continue
        if x%5 not in (1,4):continue
        if x%5==1:x=-x
        y=centered(-2*x,11)
        if abs(y)>2:continue
        opts.append((i,u,c,h,x%L,y))
    idx={}
    for X,Y in combinations_with_replacement(opts,2):
        idx.setdefault(((X[4]+Y[4])%L,X[5]+Y[5]),[]).append((X,Y))
    assert (len(opts),len(idx))==(548,146100)
    for (z,t),lst in idx.items():
        for (a,b),(x,y) in product(lst,idx.get(((1-z)%L,-2-t),())):
            if b>x:continue
            row=(a,b,x,y)
            assert (min(z[0] for z in row)>0 or min(z[1] for z in row)>0
                    or all(z[2]==11 for z in row) or all(z[3]>1 for z in row))


def verify():
    high()
    low()
    assert oddtriple()==84
    test()
    print("Single seven and doubled eleven, quartet and pattern tests   solutions 0")

if __name__=="__main__":
    verify()
