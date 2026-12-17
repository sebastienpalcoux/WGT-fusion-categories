"""Projected fixed hits with a mixed prime five at first power."""
from itertools import combinations, product
from math import gcd,prod
from pairs import centered as center,exponent_pairs
from more import period
from collections import defaultdict
from fractions import Fraction as F
from mixed5 import quartets, seven

def resolve(J,mixed=5,powers=1,N=60):
    C=prod(J)*mixed*powers
    T=(mixed,*J,*([powers] if powers>1 else []))
    divs=[x for x in range(1,C+1) if C%x==0 and (powers==1 or x%49 or not x%343)]
    L=period(N)
    S=16*27*mixed*prod(J)*(7 if powers==343 else 1)
    assert L%S==0
    def clean(a,b,c):
        if a and b and c==C:return False
        P=[x for x in (2**a,3**b,*(gcd(c,u) for u in T)) if x>1]
        if len(P)<2:return False
        if powers==343 and (a==0 or b==0) and c%343 and 2*c<=49:return False
        d=2**a*3**b*c
        for p,j in J.items():
            if d%p:
                if 2*d<=p*max(P):return False
                k=center(-j*d,p)
                if k%j or k*k>j*(p-j) or (j==1 and k*k>p-3):return False
        return True
    def valid(row,cmax):
        for x,y in combinations(row,2):
            g=gcd(x,y,S)*min(cmax.get(x,1),cmax.get(y,1))
            if g==1:return False
            for p in J:
                if x%p and y%p and g%16 and g%27 and 2*g<=p: return False
        for p,j in J.items():
            k=[center(j*x,p)//j for x in row]
            if sum(v*v for v in k)>(p-1 if j==1 else (p-3)//2):return False
        return True
    odd=[]
    b=0
    while 3**b <=(1+C)**2:
        for c in divs:
            if clean(0,b,c):
                d=3**b*c
                if powers==343 and center(d,343)**2>342:continue
                odd.extend((d,-d))
        b+=1
    OS=set(odd)
    triples=set()
    maxes={x:gcd(x,powers)//gcd(x,7) for x in odd} if powers==343 else {}
    for x,y in combinations(odd,2):
        z=-1-x-y
        if z not in OS:continue
        if powers==343 and sum(center(d,343)**2 for d in (x,y,z))>342:continue
        if valid((x,y,z),maxes):triples.add(tuple(sorted((x,y,z))))
    print('Odd',len(OS),sorted(triples))
    # Project. Retain signed coordinates and exact c for possible lifts.
    A,E=defaultdict(set),defaultdict(set)
    for (a,b),c in product(exponent_pairs(N),divs):
        if not clean(a,b,c):continue
        d=2**a*3**b*c
        if powers==343 and a<4 and b<3 and center(d,343)**2>342:continue
        for sign in (-1,1):
            (E if a else A)[sign*d%L].add((a,b,c,sign))
    first=[a for a in A if a%3]
    second=min(([a for a in A if a%p and not a%3] for p in J),key=len)
    E3=[e for e in E if e%3]
    print('Lists',len(A),len(E),len(first),len(second),len(E3),flush=True)
    cmax={z:max(gcd(c,343)for a,b,c,s in B)//gcd(z,7) for z,B in (A|E).items()} if powers==343 else {}
    partial=[]
    for AA,EE in [(first,E),(second,E3)]:
        for a in AA:
            for e in EE:
                f=(-1-a-e)%L
                if f not in E:continue
                if valid((a,e,f),cmax): partial.append((a,e,f))
    print('Partial',len(partial),flush=True)
    rows=set()
    for a,e,f in partial:
      for x in A:
        y=(x+f-e)%L
        if y not in A:continue
        g=(a+e-x)%L
        if g not in E:continue
        row=(a,x,y,g,e,f)
        if any(sum(center(pj*z,p)//pj for z in row[:3])%2!=1 for p,pj in J.items()):continue
        if not valid(row,cmax):continue
        pairs=tuple(sorted((center(u,L),center(v,L)) for u,v in zip(row[:3],row[3:])))
        rows.add(pairs)
    print('Rows',len(rows),sorted(rows))
    return triples,rows,A,E,L

def verify():
    # Allowances for all three complete exclusions
    w=F(1,64)
    def c(b):
        return w-F(1,b*b)
    for N,J,P in [(60,{11:1},343),(36,{7:1,19:1},1),
                  (36,{7:2,19:1},1),(60,{11:1,13:1},1)]:
        R=F(1,10**8)+F(6,16)+sum(F(h,p) for p,h in J.items())
        R+=(68-sum(p*h for p,h in J.items()))*w-1-F(8999,100000)
        if J.get(7)==2:
            R-=2*c(42)
        if P==343:
            assert R<16*c(10)+13*c(49)
            R-=7*c(49)
            assert 7**3>2*55
            assert 2*343-7*49-1==342
        assert R<F(1668,10000)
        print('Packets',J,'other power',P,'five-active allowance',R)
        triples,rows,A,E,L=resolve(J,5,P,N)
        assert not rows
        assert not any(sum(x<0 for x in t)==2 for t in triples)

    J={7:1,13:1}
    triples,rows,A,E,L=resolve(J,5,1,36)
    assert triples=={(-351,-105,455),(-105,-91,195)}
    assert rows=={
        ((-351,-78),(-105,168),(-91,182)),
        ((-105,-560),(195,-260),(819,364)),
        ((-105,-378),(195,-78),(455,182))}
    for pairs in rows:
        for x,y in pairs:
            assert {s for a,b,c,s in A[x%L]}=={1 if x>0 else -1}
            assert {s for a,b,c,s in E[y%L]}=={1 if y>0 else -1}
    raw=quartets(13,1,36)[1]
    final=seven(13,1,36,raw)[1]
    residue=lambda row:tuple(sorted(2**a*3**b*c%L for a,b,c in row))
    Q=[residue(row) for row in final if any(residue(row).count(x) for x in (91,351))]
    assert Q==[(91,364,624,896)]
    assert all(x%L not in Q[0] for x in (351,105,78,168,182))
    assert 624%7 and all(x%7==0 for x in (91,364,896))
    assert 3*195-624+40==1
    # Only two even positions remain in H7. Use coefficient signs
    # and the scalar product with the thirteen-packet.
    E7={(center(-x,7)*x%L,center(-x,7)*center(-x,13)) for x in E if x%7}
    assert not any(((40-d)%L,-1-z) in E7 for d,z in E7)
    print('Principal quartet',Q,'even candidates',len(E7),'survivors 0')


if __name__=='__main__':
    verify()
