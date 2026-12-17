"""A single odd pattern and its seven-packet extensions."""
from collections import defaultdict
from itertools import product
from math import gcd
from pairs import centered

def patterns(L,n):
    ev=defaultdict(list)
    for c in (35,65,455):
        for a,z in product(range(1,n+4),(-1,1)):
            ev[2*z*2**a*c%L].append((a,c,z))
    for z in (-1,1):
        ev[2*z*5824%L].append((6,91,z))
    terms=[]
    for x,y,z,b,c in product((-1,1),(-1,1),(-1,1),range(1,n+3),range(1,n+3)):
        r=(x*819,y*65*3**b,z*35*3**c)
        for t,a,e in ev.get((-1-sum(r))%L,()):
            T=r+(e*2**t*a,)*2
            if any(abs(centered(v,p))>m for v in T for p,m in ((7,1),(13,3))):continue
            if any(sum(centered(-v,p) for v in T)!=1 for p in (5,7,13)):continue
            terms.append((x,y,z,b,c,t,a,e))
    assert len(terms)==5
    assert [r for r in terms if abs(1+sum(r[:3]))==2]==[(1,1,-1,1,4,1,455,1)]
    return terms

def packet(L,n):
    T=[]
    for a,b,c in product(range(n+4),range(n+3),(5,65)):
        d=2**a*3**b*c
        j=centered(-d,7)
        t=centered(-d,13)
        if abs(j)!=1 or abs(t)>3:continue
        if gcd(d,2106)<4:continue
        if t and 2*d<=13*max(2**a,3**b,5):continue
        if 2*d<=7*max(2**a,3**b,5,13 if c==65 else 1):continue
        T.append((a,b,c,j,t,(j*d)%L))
    assert len(T)==780
    Du=defaultdict(list)
    for x in T:
        for y in T:
            if y<x:continue
            Du[(x[5]+y[5])%L].append((x,y))
    A=[i for i in T if i[:3]==(0,1,65)][0]
    rows=set()
    for B in [i for i in T if i[1]==0 and i[2]==65]:
        for C in T:
            if C[0]==0:continue
            for D,E in Du.get((-2105-A[5]-B[5]-C[5])%L,()):
                if D[0]==0:continue
                r=A,B,C,D,E
                if sum(i[3]*i[4] for i in r)!=-1 or sum(i[4]**2 for i in r)>11:continue
                rows.add(tuple(sorted(r)))
    assert len(rows)==6
    for row in rows:
        assert len(set(row))==5
    survivors={tuple(sorted((a,b,c) for a,b,c,*_ in row)) for row in rows
               if 1+sum(i[3] for i in row)==0}
    expect=set()
    for b in (2,38):
        expect.add(tuple(sorted([(0,1,65),(2,0,65),(1,b,5),(1,b,65),(6,1,5)])))
    for a in (1,37):
        expect.add(tuple(sorted([(0,1,65),(2,0,65),(a,2,65),(a,5,5),(3,1,65)])))
    assert survivors==expect

def verify():
    n=36
    L=16*27*gcd(2**n-1,3**n-1)
    assert L%455==0 and pow(2,n+4,L)==16 and pow(3,n+3,L)==27
    patterns(L,n)
    packet(L,n)
    print("Four odd positions, two fours and packets 5,7,13   patterns 5 1   extensions 6 4")

if __name__=='__main__':
    verify()
