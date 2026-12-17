from itertools import product,combinations,combinations_with_replacement
from math import gcd,prod,isqrt
from pairs import centered
Q=(7,13)
C=91

def test(a,j,n=36):
    P=5**(2*a-1)
    R=isqrt(P+P//5-1)
    def k(x,p):return centered(-(j if p==7 else 1)*x,p)
    def valid(i,u,c,h,exact):
        parts=[p for p in Q if c%p==0]
        if i:parts.append(2**i)
        if u:parts.append(3**u)
        if h>1:parts.append(h)
        if len(parts)<2:return False
        d=prod(parts)
        if abs(k(d,7))>2 or abs(k(d,13))>3:return False
        if any(2*d<=p*max(parts) for p in Q if d%p):return False
        if h<P:
            if (not i or not u) and 2*c*h<=5**a:return False
            if exact or (i<4 and u<3):
                if d<P-R or abs(k(d,P))>R or 2*d<=5**a*max(parts):return False
        return True
    coefs=(1,7,13,C)
    Hs=tuple(5**u for u in range(a))+(P,)
    odd=set()
    for u,c,h in product(range(30),coefs,Hs):
        assert 3**30>(1+C*P)**2
        if 3**u>(1+C*P)**2 or not valid(0,u,c,h,True):continue
        x=3**u*c*h
        odd.update((-x,x))
    rows=set()
    for x,y in combinations_with_replacement(sorted(odd),2):
        z=-(1+x+y)
        if z<y or z not in odd:continue
        D=(x,y,z)
        if any(gcd(v,w)==1 for v,w in combinations(D,2)):continue
        if sum(k(v,7)**2 for v in D)>j*(7-j):continue
        if sum(k(v,13)**2 for v in D)>12:continue
        if sum(k(v,P)**2 for v in D)>P+P//5-1:continue
        rows.add(D)
    assert not rows
    exact=len(odd)
    L=16*27*gcd(*(p**n-1 for p in (2,3)))
    assert L%(C*5)==0 and all(pow(p,n+v,L)==p**v for p,v in ((2,4),(3,3)))
    odd=set();ev=set();full=set()
    for i,u,c,h in product(range(n+4),range(n+3),coefs,Hs):
        if not valid(i,u,c,h,False):continue
        d=2**i*3**u*c*h
        for x in (d,-d):
            (ev if i else odd).add(x%L)
            if h==P: full.add(x%L)

    eq={}
    for x in odd:
        for y in odd:
            if gcd(x,y,L)>1:eq.setdefault((x-y)%L,[]).append((x,y))
    count=0
    for z in odd:
        for e in ev:
            f=(-1-z-e)%L
            if f<e or f not in ev:continue
            for x,y in eq.get((e-f)%L,()):
                count+=1
                T=[x,y,z,e,f]
                if any(gcd(v,w,L)==1 for v,w in combinations(T,2)):continue
                if sum(k(v,7)**2 for v in T)>j*(7-j):continue
                if sum(k(v,13)**2 for v in T)>12:continue
                if any(gcd(v,w,L)*2<=p for v,w in combinations(T,2) for p in Q if v%p and w%p and (p==13 or j==1 or abs(k(v,7))==2 or abs(k(w,7))==2)):continue
                if any(gcd(v,w,L)*2<=25 for v,w in combinations(T,2) if v not in full and w not in full and (v%5 or w%5)):continue
                raise AssertionError(T)
    return exact,len(odd),len(ev),count

def verify():
    n=36
    L=16*27*5*gcd(*(p**n-1 for p in (2,3,5)))
    assert all(pow(p,n+h,L)==p**h for p,h in ((2,4),(3,3),(5,1)))
    coeffs={h*2**i*3**u%L for h in range(1,183,2) if gcd(h,3*5*7*13)==1
            for i in range(4,n+4) for u in range(3,n+3)}
    assert all((1+91*5**c)%L not in coeffs for c in range(7,n+7,2))
    def crt(i,b,P,j,s):
        U=2**i*3**b
        return (U*13*P*j-s)%7==0 and (U*7*P-s)%13==0 and (U*91-s)%5==0
    cases={(i,b,a,j,s) for i,b,a,j,s in product(range(12),range(12),(2,3),(1,2),(-1,1))
           if crt(i,b,5**(2*a-1),j,s)}
    assert cases=={(2,2,2,1,1),(4,0,3,1,1),(6,10,2,2,1),(8,8,3,2,1)}
    for i,P,minimum in ((2,125,182),(4,3125,1896)):
        assert next(b for b in range(2,minimum+1) if crt(i,b,P,1,1) and
                    (2**i*3**b*91-1)%P==0)==minimum
    results=[test(a,j) for a,j in product((2,3),(1,2))]
    assert results==[(114,472,22580,6),(122,496,22608,2),
                     (126,542,30030,0),(110,518,30018,0)]
    print("Sparse five and packets seven, thirteen",results)
if __name__=='__main__':
    verify()
