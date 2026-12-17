"""Rank-free six-four tests at three packet primes and two unrestricted exponents."""
from itertools import combinations,combinations_with_replacement,product
from math import gcd,prod
from more import legitimate,period
from pairs import centered,exponent_pairs,shift_candidates
def cases():
    for j in (1,2):
        for q,n in ((17,48),(19,36)):
            yield (5,7,q),(1,j,2),n
        for a,b in ((1,2),(2,1)):
            yield (7,11,13),(j,a,b),60
        for a in (1,2):
            yield (7,11,17),(j,a,1),60
        yield (7,11,19),(j,1,1),36
        yield (7,13,17),(j,1,1),48
    yield (7,11,19),(2,2,1),60
def applies(x):
    return (x.m==6 and x.S[:2]==(2,3) and
        any(x.S[2:]==P and x.J==dict(zip(P,J)) for P,J,n in cases()))

def solve(P,J,n):
 C=prod(P)
 D=[1]
 for p in P:D += [p*q for q in D]
 L=period(n)
 Q=[(p,j) for p,j in zip(P,J) if not L%p]
 def valid(a,b,c):
    d=(1<<a)*3**b*c
    if not legitimate(a,b,c,P,J):return False
    return all(centered(j*d,p)**2<=j*(p-j)-2 for p,j in zip(P,J))
 def exact(R):
    return all(sum(centered(j*d,p)**2 for d in R)<=j*(p-j) for p,j in zip(P,J)) and all(gcd(x,y)>prod(p for p in P if x%p and y%p) for x,y in combinations(R,2))
 odd=set();b=0
 while 3**b <= (1+C)**2:
    for c in D:
        if valid(0,b,c):
            d=3**b*c
            odd.update((d,-d))
    b+=1
 triples=set()
 for x,y in combinations_with_replacement(sorted(odd),2):
    z=-1-x-y
    if z>=y and z in odd and exact((x,y,z)):triples.add((x,y,z))
 n_exact=len(odd)
 assert not triples
 odd=set();even=set()
 for (a,b),c in product(exponent_pairs(n),D):
    if a and b and c==C:continue
    if (int(a>0)+int(b>0)+sum(c%q==0 for q in P))<2:continue
    d=(1<<a)*3**b*c
    if any(d%p and (centered(j*d,p)%j or centered(j*d,p)**2>j*(p-j)-2) for p,j in Q):continue
    parts=[1<<a,3**b]+[p for p in P if not c%p]
    if any(c%p and 2*d<=p*max(parts) for p,j in Q):continue
    d=((1<<a)*pow(3,b,L)*c)%L
    (even if a else odd).update((d,L-d))
 parity={x:sum((centered(j*x,p)%2)<<i for i,(p,j) in enumerate(Q)) for x in odd}
 goal=sum((j%2)<<i for i,(p,j) in enumerate(Q))

 possible=shift_candidates(odd,even,L)
 out=set();candidate=0
 for x,y in combinations_with_replacement(sorted(odd),2):
    for z in possible(x,y):
        if z<y or parity[z]!=goal^parity[x]^parity[y]:continue
        h=-(1+x+y+z)//2
        for t in (h,h+L//2):
            if (x+t)%L not in even or (y+t)%L not in even or (z+t)%L not in even:continue
            candidate+=1
            R=(x,y,z,(x+t)%L,(y+t)%L,(z+t)%L)
            if any(sum(centered(j*d,p)**2 for d in R)>j*(p-j) for p,j in Q):continue
            bad=False
            for u,v in combinations(R,2):
                g=gcd(u,v,L)
                if len(Q)==len(P) and g%16 and g%27 and g<=prod(p for p,j in Q if u%p and v%p):
                    bad=True;break
            if not bad:out.add(R)
 print('All packets',P,J,n,n_exact,len(odd),len(even),candidate,len(out))
 assert not out
 return triples,out
def verify():
    for P,J,n in cases():solve(P,J,n)
if __name__=='__main__':verify()

