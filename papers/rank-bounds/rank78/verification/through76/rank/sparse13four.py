"""Four fours, three packets and simple activity at thirteen."""
from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod,isqrt
from pairs import centered,exponent_pairs
from more import period
Q=(5,7,11)
C=385
P=2197
R=isqrt(P+P//13-1)
def k(x,p):return centered(-x,p)
def valid(i,u,c,h,exact,j=2):
    parts=[p for p in Q if c%p==0]
    if i:parts.append(2**i)
    if u:parts.append(3**u)
    if h>1:parts.append(h)
    if len(parts)<2:return False
    d=prod(parts)
    if abs(k(d,5))>1 or abs(k(d,11))>2:return False
    if j==2 and abs(k(d,7))==2:return False
    if j==1 and abs(k(d,7))>2:return False
    if any(2*d<=p*max(parts) for p in Q if d%p):return False
    if h<P:
        if (not i or not u) and 2*c*h<=169:return False
        if exact or (i<4 and u<3):
            if d<P-R or abs(k(d,P))>R or 2*d<=169*max(parts):return False
        elif h==13 and 13*abs(k(d//13,13))>R:return False
    return True
def oddtriple(j):
    odd=set()
    for u,c,h in product(range(28),[1,5,7,11,35,55,77,385],(1,13,P)):
        assert 3**28>(1+C*P)**2
        if 3**u>(1+C*P)**2 or not valid(0,u,c,h,True,j):continue
        x=3**u*c*h
        odd.update((-x,x))
    rows=set()
    for a,b in combinations_with_replacement(sorted(odd),2):
        c=-(1+a+b)
        if c<b or c not in odd:continue
        D=(a,b,c)
        if any(gcd(x,y)==1 for x,y in combinations(D,2)):continue
        if any(sum(k(x,p)**2 for x in D)>p-1 for p in (5,11)):continue
        if sum(k(x,P)**2 for x in D)>P+P//13-1:continue
        rows.add(D)
    assert not rows
    return len(odd)
def test(n=60,j=2):
    L=period(n)
    H=16*27*385*13
    assert L%H==0
    odd=set();ev=set()
    for (i,u),c,h in product(exponent_pairs(n),[1,5,7,11,35,55,77,385],(1,13,P)):
        if not valid(i,u,c,h,False,j):continue
        d=2**i*3**u*c*h
        for x in (d,-d):
            (ev if i else odd).add(x%L)
    if j==2:
        ev={x for x in ev if abs(k(x,7))<=1}
    print("Modulo",L,"odd and even lists",len(odd),len(ev),flush=True)
    eq=set()
    for x in odd:
        for y in odd:
            if j==2 and x%7 and y%7:
                if abs(k(x,7))!=3 or (x+y)%L:continue
            elif j==2 and (abs(k(x,7))==3 or abs(k(y,7))==3):continue
            if gcd(x,y,H)>1:
                eq.add((x-y)%L)
    count=0
    for z in odd:
        if j==2 and abs(k(z,7))>1:continue
        for e in ev:
            f=(-1-z-e)%L
            if f<e or f not in ev:continue
            count+=(e-f)%L in eq
    assert not count
    return count

def large():
    L=16*27*13*gcd(2**180-1,3**180-1,13**180-1)
    assert all((q**(b+180)-q**b)%L==0 for q,b in ((2,4),(3,3),(13,1)))
    U={pow(2,i,L)*pow(3,j,L)%L for i,j in product(range(4,184),range(3,183))}
    for c in (35,55,77,385):
        D={(c*pow(13,a,L)+s)%L for a,s in product(range(5,185,2),(-1,1))}
        D={d for d in D if not d%(16*27)}
        if not D:continue
        for h in range(1,771,2):
            if gcd(h,c*13*3)>1 or h>2*c*gcd(h,385//c):continue
            assert all(h*x%L not in D for x in U)

def verify():
    large()
    T={(i,j,s) for i,j,s in product(range(2,62),range(2,62),(-1,1))
       if (2**i*3**j*385+s)%13==0 and
          all((2**i*3**j*(385//q)*P*b+s)%q==0 for q,b in ((5,1),(7,2),(11,1)))}
    assert {i for i,j,s in T}=={7,19,31,43,55}
    size=oddtriple(2)
    count=test()
    print("Single thirteen, doubled seven",size,"odd exact,",count,"patterns, survivors 0")

if __name__=='__main__':
    verify()
