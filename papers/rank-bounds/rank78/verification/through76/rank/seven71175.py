"""Six fours with 5,11 and sparse seven."""
from itertools import product, combinations
from math import gcd, prod
from pairs import centered, exponent_pairs
from more import period
from collections import defaultdict
P=(5,11,7**3)
C=prod(P)
divs=[d for d in range(1,C+1) if C%d==0 and (d%49 or not d%343)]
def valid(row,S,mult,j):
    H=16*27*prod(S)
    for x,y in combinations(row,2):
        g=gcd(H,x,y)*min(mult[x],mult[y])
        if (g%16 and g%27 and g<=prod(p for p in S if x%p and y%p)):return False
    return all(sum(centered(u*x,p)**2 for x in row)<=u*(p-u) for p,u in zip(S,(1,j)))
def lists(n,S,j):
    L=period(n)
    assert L%(16*27*prod(S))==0
    odd,even=defaultdict(set),defaultdict(set)
    for (a,b),c in product(exponent_pairs(n),divs):
        if a and b and c==C:continue
        d=2**a*3**b*c
        fs=[gcd(c,p) for p in P if gcd(c,p)>1]+([2**a] if a else [])+([3**b] if b else [])
        if len(fs)<2 or any(d%p and 2*d<=p*max(fs) for p in S):continue
        for t in (-1,1):
            d=t*2**a*3**b*c%L
            if not a and d%5 not in (0,4):continue
            if centered(d,5)**2>2:continue
            v=centered(j*d,11)
            if v%j or v*v>j*(11-j) or (j==1 and v*v>8):continue
            (even if a else odd)[d].add((a,b,c,t))
    return odd,even
def rare(j):
    S=P[:-1]
    n=60
    L=period(n)
    A,E=lists(n,S,j)
    first=[a for a in A if a%5]
    B=[e for e in E if not e%5]
    B3=[e for e in B if e%3]
    assert (len(A),len(E),len(first),len(B),len(B3))==(593,39814,117,26386,1388)
    mult={z:max(gcd(c,343)for a,b,c,t in B) for z,B in (A|E).items()}
    T=set()
    for a in first:
        for e in B if a%3 else B3:
            f=(-1-a-e)%L
            if f in E and valid((a,e,f),S,mult,j):
                T.add((a,e,f))
    assert len(T)==36
    rows=set()
    for a,e,f in T:
        for x in A:
            y=(x+f-e)%L
            g=(a+e-x)%L
            if y not in A or g not in E:continue
            if any(sum(centered(u*z,p) for z in (a,x,y))%2!=u%2 for p,u in zip(S,(1,j))):continue
            U=(a,x,y,g,e,f)
            if valid(U,S,mult,j):rows.add(U)

    assert {tuple(centered(z,L) for z in U) for U in rows}=={
        (2079,-55,945,594,-1540,-540),(-231,945,55,-616,560,-330)}
    assert centered((4-j)*55,343)**2>(4-j)*392
    print("Seven cube, eleven index",j,"partial triples",len(T),"rows",len(rows),"survivors 0")

def odd_hits(j):
    h=4-j
    odd=[]
    assert 3**22>(C+1)**2
    for i,c,t in product(range(22),divs,(-1,1)):
        if 3**i>(C+1)**2:continue
        d=t*3**i*c
        fs=[gcd(c,p) for p in P if gcd(c,p)>1]+([3**i] if i else [])
        if len(fs)<2 or any(d%p and 2*abs(d)<=p*max(fs) for p in [5,11]):continue
        if centered(d,5)**2>2 or centered(h*d,343)**2>h*392:continue
        if centered(j*d,11)%j or centered(j*d,11)**2>j*(11-j):continue
        odd.append(d)
    assert len(odd)==(110 if j==1 else 102)
    for x,y in product(odd,repeat=2):
        z=-1-x-y
        if x>y or y>z or z not in odd:continue
        R=x,y,z
        if any(gcd(a,b)<=prod(p for p in (5,11) if a%p and b%p) for a,b in combinations(R,2)):continue
        assert sum(centered(h*a,343)**2 for a in R)>h*(392-h)
def verify():
    for j in (1,2):
        odd_hits(j)
        rare(j)
if __name__=="__main__":verify()
