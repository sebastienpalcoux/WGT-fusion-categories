"""Doubled seven with a five-packet, sparse thirteen and optional 11-packet."""
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, prod
from fractions import Fraction as F

BASES=(2,3,13)

@cache
def modulus(n):
    h=[]
    for p in BASES:
        x=gcd(*(q**n-1 for q in BASES if q!=p))
        a=0
        while x%p==0:
            a+=1
            x//=p
        h.append(a)
    L=gcd(*(p**n-1 for p in BASES))*prod(p**a for p,a in zip(BASES,h))
    assert n%2==L%35==0
    assert all(a>=1 and pow(p,n+a,L)==pow(p,a,L) for p,a in zip(BASES,h))
    return L,tuple(h)

def supports(eleven):
    # Three support masks for 2,3,13,5[,11], in this order.
    for a,b,c in product(range(1,32 if eleven else 16),repeat=3):
        if b>=c or a&b&c:continue
        if not (a&b and a&c and b&c):continue
        if sum(bool(t&8) for t in (a,b,c))==2:yield a,b,c

def k(v):return ((-v+5)%11)-5

def exact(t,h):
    if all(a<b for a,b in zip(t,h)):
        return t[3]*prod(p**a for p,a in zip(BASES,t))

def compatible(row,h,eleven):
    if eleven and any((exact(t,h) or 2149)<2149 for t in row):return False
    for s,t in combinations(row,2):
        z=tuple(min(a,b) for a,b in zip(s[:3],t[:3]))+(gcd(s[3],t[3]),)
        g=exact(z,h)
        if g is None:continue
        J=7
        if eleven and s[3]%11 and t[3]%11:J*=11
        if all(u[2]%2==0 or u[2]<min(h[2],3) for u in (s,t)):J*=13
        if 2*g<=J:return False
    return True

def stage(eleven,n,previous):
    L,h=modulus(n)
    if eleven:assert L%11==0
    if previous is None:seeds=supports(eleven)
    else:
        old,seeds=previous
        M,g=modulus(old)
        assert n%old==L%M==0 and all(a<=b for a,b in zip(g,h))
    powers=[[pow(p,a,L) for a in range(n+z)]for p,z in zip(BASES,h)]
    @cache
    def terms(t,scale):
        if previous is None:
            f=(5 if t&8 else 1)*(11 if t&16 else 1)
            ranges=[range(1,n+z) if t&(1<<i) else (0,) for i,z in enumerate(h)]
        else:
            f=t[3]
            ranges=[(a,) if a<b else range(a,n+z,old) for a,b,z in zip(t,g,h)]
        table=defaultdict(list)
        for a,b,c in product(*ranges):
            v=f*powers[0][a]*powers[1][b]*powers[2][c]%L
            if v*scale%7==1:v=(-v)%L
            if v*scale%7!=6 or (f%5 and v%5!=1):continue
            if eleven and abs(k(v))>2:continue
            table[v].append((a,b,c,f))
        return table
    result=set()
    for seed in seeds:
        tables=[terms(x,s)for x,s in zip(seed,(2,1,1))]
        i,j,l=sorted(range(3),key=lambda i:len(tables[i]))
        vals=[0]*3
        for x,y in product(tables[i],tables[j]):
            z=(1-x-y)%L
            if z not in tables[l]:continue
            vals[i],vals[j],vals[l]=x,y,z
            if eleven:
                q=[k(t) for t in vals]
                if sum(q)!=-1 or 2*q[0]**2+q[1]**2+q[2]**2>10:continue
            for row in product(*(t[v] for t,v in zip(tables,vals))):
                if compatible(row,h,eleven):result.add(row)
    terms.cache_clear()
    print('Eleven present',eleven,'period',n,'rows',len(result))
    return n,result

def verify():
    for eleven,periods,counts in [(False,(36,180),(42,0)),
                                 (True,(60,180,540,7020),(157,7,3,1))]:
        previous=None
        for n,a in zip(periods,counts):
            previous=stage(eleven,n,previous)
            assert len(previous[1])==a
    assert previous[1]=={((2,9,0,55),(0,10,1,5),(1,0,5,11))}
    assert modulus(7020)[1]==(4,4,2)
    assert (-2*220*3**9)%7==(-65*3**10)%7==(22*13**5)%7==6
    assert (220+3*65)*7>22*130
    R=F(1,10**8)+F(2,16)+F(1,5)+F(2,7)+F(1,11)+F(43,64)-1
    assert R<25*(F(1,64)-F(1,169**2))
    assert 13**3-48==2149 and 48**2<=13**3+13**2-1<49**2

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    verify()
