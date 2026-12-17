"""Independent, rank-78 m=3 single sparse projection check.
Optionally supply the directory with the profile tables for the routing audit."""
import csv,sys
assert __debug__ and len(sys.argv)<=2
from pathlib import Path
from math import prod
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from ast import literal_eval

SPECS=((5,(7,11),4),(5,(7,13),3),(7,(5,11,13),2),(11,(5,7),3),(13,(5,11),1),(17,(5,7,11),1),(17,(5,-7,11),1))
def decode(row):
    n,m,k,*tail=row
    assert n==78
    S=tail[:k]
    i=k+1+tail[k]
    E=tuple(tail[k+1:i])
    J={q:j for q,j in zip(S,tail[i:i+k]) if j}
    assert max(J.values(),default=0)<=25
    return m,S,E,J,tail[i+k],tail[i+k+1:i+2*k+1]

def check_rows():
    base=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parent
    with (base/'profiles.tsv').open() as f:
        routed={int(row['id']) for row in csv.DictReader(f,delimiter='\t') if row['exclusion']=='sq:projection379'}
    assert len(routed)==14
    rows={int(i):literal_eval(s) for i,s in (line.split(' ',1) for line in (base/'profiles.txt').read_text().splitlines())}
    with (base/'recursive.tsv').open() as f:
        assert not routed.intersection(int(row['preliminary']) for row in csv.DictReader(f,delimiter='\t'))
    for p,T,A in SPECS:
        J={abs(q):1+(q<0) for q in T}
        found=[]
        for i in sorted(routed):
            m,S,E,P,h,L=decode(rows[i])
            if J!=P or S!=sorted([2,3,p,*J]):continue
            assert m==3 and h==1 and E in ((),(6,)) and min(L[:2])>=2
            assert L[S.index(p)]>=3
            found.append((i,E))
        assert sorted(e for i,e in found)==[(),(6,)]
        print(p,T,'preliminary',found)

def allowance(p,J,A):
    c=lambda d:F(1,64)-F(1,d*d)
    R=F(1,10**8)+F(3,16)+F(74-sum(q*j for q,j in J.items()),64)+sum(F(j,q) for q,j in J.items())-1
    assert R<(p*p-2)*c(p*p)
    assert all(i*p*c(p*p)+(d-i)*(p-1)*c(p**3)>R for d in range(A+1,p) for i in range(1,d+1))
    return R

def first50(p,J,A):
    K=prod(J)
    count=0
    for alpha,gamma in product((2,3),range(3,50,2)):
        z=K*(1<<alpha)*p**gamma
        # A loose upper bound on 3**beta, taking even just the smallest packet
        q=min(J)
        lim=z**(q-2)
        y=9
        while y<lim:
            for e in (1,-1):
                if any((e*j*y*(z//q)-1)%q for q,j in J.items()): continue
                count+=1
                a=pow(e*K*y*(1<<alpha),-1,p**gamma)
                digits=[]
                while a:
                    a,u=divmod(a,p*p)
                    digits.append(u)
                # Numerator has <= A unit p^2 powers, one at exponent 0.
                assert not (len(digits)<=(gamma-1)//2 and sum(digits)<=A and digits[0]), (p,J,alpha,gamma,y,digits)
            y*=3
    return count

def tail(p,J,A):
    # Direct lifting of powers of three, without a primitive root or a bound on beta other than rank.
    M=p**50
    order=1
    while pow(3,order,p)!=1:order+=1
    first={pow(3,i,M)%p:(i,pow(3,i,M)) for i in range(order)}
    steps=[]
    H=p
    for m in range(2,51):
        co=pow(3,order,M)
        step=1 if co%(H*p)==1 else p
        tab={pow(co,j,H*p):(j*order,pow(co,j,M)) for j in range(step)}
        assert len(tab)==step
        steps.append((H*p,tab))
        H*=p
        order*=step
    assert order>2**75
    lo=order
    for digits in combinations_with_replacement([0]+[p**i for i in range(0,50,2)],A-1):
        r=(1+sum(digits))*prod(J)
        for s in (4,-4,8,-8):
            x=pow(s*r,-1,M)
            if x%p not in first: continue
            a,y=first[x%p]
            t=y*s*r%M
            for m,tab in steps:
                if pow(t,-1,m) not in tab:break
                dx,dy=tab[pow(t,-1,m)]
                a+=dx
                t=t*dy%M
            else:
                assert a<order and pow(3,a,M)==x
                lo=min(lo,a)
    assert lo>2**75
    return lo

if __name__=='__main__':
    assert __debug__
    check_rows()
    for p,T,A in SPECS:
        J={abs(q):1+(q<0) for q in T}
        print(p,T,'allowance',allowance(p,J,A),'small packet matches',first50(p,J,A),'tail minimum',tail(p,J,A))
