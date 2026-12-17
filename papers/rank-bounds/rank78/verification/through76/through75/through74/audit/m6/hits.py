"""Check the six m=6 four-odd hits using complete power cycles.

The three projections are 5,11 with a mixed first power at 7,
5,11 with 7^3 sparse and index at 11 one or two, and 5,7,11 with 23.
No import from the certificate. Congruences at 7 (mixed or sparse)
and 23 (projected) are discarded. Degree signs are recovered separately.
"""
from math import gcd,prod
from itertools import product,combinations
from collections import defaultdict

def center(x,p):
    x=x%p
    return x if x*2<=p else x-p

def orbit(p,L):
    u=1;out={}
    while u not in out:
        out[u]=len(out)
        u=u*p%L
    print('L',L,'base',p,'orbit',len(out),'preperiod',out[u])
    return out

def signatures(S,extra):
    C=prod(S)
    fac=[x for x in range(1,C+1) if C%x==0]
    return [(x,y) for x,y in product(fac,extra)]

def generate(A,B,L,S,extra):
    # Entire group of signed hits, plus the candidate H5 extension.
    odd,even=defaultdict(set),defaultdict(set)
    for (r,a),(s,b),(t,u) in product(A.items(),B.items(),signatures(S,extra)):
        d=s*r*t*u%L
        parts=[q for q in S if not t%q]+[x for x in (min(16,2**a),min(27,3**b),u) if x>1]
        if len(parts)<2:continue
        if a and b and t==prod(S) and u==max(extra):continue
        if any(d%p and 2*prod(parts)<=p*max(parts) for p in S):continue
        if any(center(d,p)**2>p-3 for p in S):continue
        for sig in (1,-1):
            v=sig*d%L
            if not a and v%5 and v%5!=4:continue
            (even if a else odd)[v].add((a,b,t,u,sig))
    return odd,even

def match(A,B,L,S,extra):
    odd,even=generate(A,B,L,S,extra)
    bounds={x:max(k[3] for k in recs) for x,recs in (odd|even).items()}
    sat=16*27*prod(S)
    def safe(row,j):
        for p in S:
            i=j if p==11 else 1
            coeffs=[center(-i*x,p) for x in row]
            if any(k%i for k in coeffs):return False
            if sum(k*k for k in coeffs)>i*(p-i):return False
        for x,y in combinations(row,2):
            g=gcd(x,y,sat)
            if g%16 and g%27:
                if min(bounds[x],bounds[y])*g <= prod(p for p in S if x%p and y%p):return False
        return True
    odd1=[a for a in odd if a%5]
    even0=[e for e in even if not e%5]
    even3=[e for e in even0 if e%3]
    print('Signed lists',S,extra,len(odd),len(even),len(odd1),len(even0),len(even3))
    for j in ((1,2) if 343 in extra else (1,)):
        rows=set()
        n=0
        for a in odd1:
            for e in (even3 if a%3==0 else even0):
                f=(-1-a-e)%L
                if f not in even or not safe((a,e,f),j):continue
                n+=1
                for g in even:
                    # e1=g gives the common shift g-a at all three indices.
                    x=(e-g+a)%L
                    if x not in odd:continue
                    y=(f-g+a)%L
                    if y not in odd:continue
                    U=(a,x,y,g,e,f)
                    if any((sum(center(i*d,p) for d in (a,x,y))-i)%2
                           for p in S for i in (j if p==11 else 1,)):continue
                    if safe(U,j):
                        rows.add(tuple(center(v,L) for v in U))
        print('Index at 11',j,'compatible first equations',n,'rows',len(rows))
        for U in sorted(rows):
            print(' ',U)
            if 343 in extra or 23 in extra:
                # Along every realization, |55| is exact, since 55
                # is coprime to 2*3 and the other factors are bounded.
                assert 55 in map(abs,U)
                assert prod(S)*max(extra)+55<L and L%6==0
                if 23 in extra:
                    assert center(55,23)**2>23-3
                else:
                    h=4-j
                    assert center(55*h,343)**2>392*h
            else:
                for i,v in enumerate(U):
                    signs={t[-1] for t in (odd if i<3 else even)[v%L]}
                    assert signs=={1 if v>0 else -1}
        assert rows <= {(-231,945,55,-616,560,-330),(2079,-55,945,594,-1540,-540)}
    return rows

if __name__=='__main__':
    L=16*27*gcd(2**60-1,3**60-1)
    A,B=orbit(2,L),orbit(3,L)
    for S,extra in [((5,11),(1,7)), ((5,11),(1,7,343)),((5,7,11),(1,23))]:
        match(A,B,L,S,extra)
