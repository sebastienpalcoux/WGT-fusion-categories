"""A doubled eleven with ordinary packets at five and thirteen."""
from itertools import product,combinations,combinations_with_replacement
from collections import defaultdict
from math import gcd,prod
from more import period,legitimate
from pairs import centered,exponent_pairs
P=(5,11,13)
J=(1,2,1)
C=prod(P)
D=(1,5,11,13,55,65,143,715)
L=period(60)
H=16*27*C
assert L%H==0
def k(d,p):return centered(-(2 if p==11 else 1)*d,p)
def pair(x,y,exact=False,strong=True):
    g=gcd(x,y) if exact else gcd(x,y,H)
    if not exact and (g%16==0 or g%27==0):return True
    if g==1:return False
    B=prod(p for p in P if x%p and y%p)
    return (g if strong else 2*g)>B
def valid(a,b,c,fixed=True):
    d=2**a*3**b*c
    if abs(k(d,11))>2 or abs(k(d,13))>3 or abs(k(d,5))>1:return False
    if fixed:return legitimate(a,b,c,P,J)
    return sum([bool(a),bool(b),*(c%p==0 for p in P)])>=2
def budget(row):return all(sum(k(x,p)**2 for x in row)<=j*(p-j) for p,j in zip(P,J))
def triples():
    pool={s*3**b*c for b,c,s in product(range(15),D,(-1,1)) if valid(0,b,c)}
    out=[]
    for x,y in product(pool,repeat=2):
        z=-1-x-y
        if z not in pool:continue
        if budget((x,y,z)) and all(pair(a,b,True) for a,b in combinations((x,y,z),2)):
            out.append((x,y,z))
    assert len(pool)==74 and not out
def patterns():
    odd=set();even=set()
    for (a,b),c in product(exponent_pairs(60),D):
        if a and b and c==C:continue
        if not valid(a,b,c,a!=0):continue
        d=2**a*3**b*c%L
        (odd if a==0 else even).update([d,L-d])
    efree=[x for x in even if x%3]
    assert (len(odd),len(even),len(efree))==(384,14154,902)
    keep=defaultdict(list)
    for z in odd:
        if abs(k(z,11))==1:continue
        for e in (efree if z%3==0 else even):
            f=(-1-z-e)%L
            if f not in even:continue
            R=(z,e,f)
            if not budget(R) or not all(pair(a,b) for a,b in combinations(R,2)):continue
            if any(sum(k(x,p)for x in R)!=j for p,j in zip(P,J)):continue
            keep[(e-f)%L].append(R)
    assert sum(map(len,keep.values()))==49
    out=set()
    for x,y in product(odd,repeat=2):
        for z,e,f in keep.get((x-y)%L,()):
            R=x,y,z,e,f
            if not budget(R):continue
            if (abs(k(x,11))==1 or abs(k(y,11))==1) and x+y!=L:continue
            if x!=L-y and not pair(x,y):continue
            if any(not pair(a,b)for a,b in product((x,y),(z,e,f))):continue
            if any(k(x,p)-k(y,p)!=k(e,p)-k(f,p) for p in P):continue
            out.add(R)
    assert {tuple(centered(x,L) for x in R)for R in out}=={
        (-715,351,-495,-286,780),(-351,715,-495,-286,780)}
    codes=defaultdict(list)
    keys=(715,351,495,286,780)
    for (a,b),c in product(exponent_pairs(60),D):
        d=2**a*3**b*c%L
        for s in (-1,1):
            if s*d%L in keys:
                codes[s*d%L].append((a,b,c,s))
    assert [codes[x] for x in keys]==[
        [(0,0,715,1)],[(0,3,13,1)],[(0,2,55,1)],[(1,0,143,1)],[(2,1,65,1)]]

def verify():
    exponents=[(a,b,s)for a,b,s in product(range(1,61),range(1,61),(-1,1))
               if all((2**a*3**b*(C//p)*j+s)%p==0 for p,j in zip(P,J))]
    assert len(exponents)==15 and all(a%4==0 for a,b,s in exponents)
    triples()
    patterns()
    print("Doubled eleven on 2351113   triples 0, halves 49, paired solutions 2")

if __name__=='__main__':
    verify()
