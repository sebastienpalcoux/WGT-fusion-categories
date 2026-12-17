"""Check sparse exponent rectangles by bounding *every* prime power.
Use the stated thresholds. Compare every resulting tuple with the main
calculation. Do not recurse on the signed residual or the smaller power.
"""
from collections import defaultdict
from itertools import product
from math import prod
from pathlib import Path
import sys

assert __debug__
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import sparse76,six79,release,fewtwo79

from fractions import Fraction as F

def inputs():
    w=F(1,64)
    def c(r):return w-F(1,r*r)
    for row in six79.cases:
        p,q,J,m,l,f,A=six79.unpack(row)
        n=1+int(q>0)+sum(h%2 for h in J.values())
        D=2*c(42) if J.get(7)==2 else (2*c(110) if J.get(11)==2 else 0)
        B=F(1,10**8)+F(6,16)+71*w-1+sum(t*(F(1,z)-w*z) for z,t in J.items())-D-2*c(9)
        B-=min(F(8999,100000)+(n-1)*c(20),7*c(40)+max(1,n-2)*c(20))
        if l==2:
            assert row==(5,7,(),2,2,2,2)
            continue
        if q:B-=q*c(q*q)
        A0=max([0]+[u for u in range(1,p) if ((p-1)*u+1)*c(p*p)<=B])
        assert A<=A0 and (p*p-p+1)*c(p*p)>B
        if f<=A0:yield 'six79',p,A0,f,q,J,(3,2),(112,112)
    for p,q,J,f,A,u,v in (*release.CUTS,
           (5,11,{7:2},2,3,120,120),(5,13,{7:1},1,2,120,120),
           (13,0,{5:1,7:1},2,2,120,120),(7,17,{5:1},1,1,120,120),
           (7,17,{5:1},1,2,17,11),(11,13,{5:1,7:2},1,2,17,11)):
        yield 'mfour79',p,A,f,q,J,(2,2),(u,v)
    yield 'quaddual79',5,3,1,7,{},(2,2),(44,80)
    yield 'quaddual79',7,2,1,5,{},(2,2),(44,80)
    yield 'low71379',7,2,1,None,{5:1,13:1},(2,2),(118,128)

def dual(low=(3,2),high=(112,112)):
    """Both digit sums two. The product has at most four nonzero steps.
    Bound the entire 5-power by (4U+1)^8, independently of its order.
    Invert the other digit expansion modulo the first two powers of 7.
    The exact 7-valuation of U*5^g - 1 gives the second exponent if
    that digit occurs at a positive position.
    """
    powers=defaultdict(list)
    top=(4*2**111*3**111+1)**8
    x=5**3
    g=3
    while x<=top:
        for d in (1,2):powers[pow(x*d,-1,49)].append((x,g,d))
        x*=25
        g+=2
    for a,b,s in product(range(low[0],high[0]),range(low[1],high[1]),(1,-1)):
        U=s*2**a*3**b
        top=(4*abs(U)+1)**8
        for P,g,d in powers.get(U%49,()):
            if P>top:break
            iseven=0
            if d==1:
                delta=U*P-1
                while delta%7==0:
                    delta//=7
                    iseven+=1
                if iseven%2:continue
            delta=(1+7**iseven)*U*P-1
            h=0
            while delta%7==0:
                h+=1
                delta//=7
            for i in range(iseven+3,h+1,2):
                C=pow(U*7**i,-1,P)-1
                if C==0:continue
                for j in range(0,g-2,2):
                    if C==5**j:yield a,b,s,g,i,C+1,1+7**iseven

def rectangles(p,A,f,q,J,lo,hi):
    # Write U=|v|. Let H=U(sum of digit budgets)+1. After i nonzero
    # digits in increasing denominator order, their lcm D is <=
    # H^(2^i-1), since a next denominator B is <= HD and D' <= BD.
    # With q present, each P is <= H^(2^A) since i <= A before P.
    # With only p, D'=B at each step, so P<=H^A.
    base=prod(J)
    def bound(U):
        if q:
            return ((A+1)*U+1)**(1<<A)
        return (A*U+1)**A

    last=bound(base*2**(hi[0]-1)*3**(hi[1]-1))
    squares=p*p
    lower={pow(c,-1,squares) for c in range(1,A+1)}
    powers=defaultdict(list)
    P=p**3
    n=2
    while P<=last:
        if q:
            powers[pow(P,-1,q**3)].append((P,n))
        P*=squares
        n+=1
    # P now exceeds the bound for every point in this rectangle.
    full_precision=P
    def valid(N):
        return all((i*(N//r)-1)%r==0 for r,i in J.items())
    for a,b in product(range(lo[0],hi[0]),range(lo[1],hi[1])):
        U=base*(2**a)*(3**b)
        ceiling=bound(U)
        for sign in (1,-1):
            v=sign*U
            if not q:
                if v%squares not in lower: continue
                # Compute all digits at once by inverting in a sufficiently
                # large modulus. The omitted highest digit must be zero mod p.
                inverse=pow(v,-1,full_precision)
                P=p**3
                digits=[]
                while P<=ceiling:
                    inverse,c=divmod(inverse,squares)
                    digits.append(c)
                    if sum(digits)>A: break
                    if sum(digits)>=f and inverse%p==0 and valid(v*P):
                        yield a,b,sign,len(digits)+1,tuple(digits),None
                    P*=squares
            else:
                # The digit at q is a single one. For every P, factor
                # vP-1 locally at q. This gives all possible powers Q
                # irrespective of which of P and Q is smaller.
                for P,n in powers.get(v%(q**3),()):
                    if P>ceiling: break
                    delta=v*P-1
                    assert delta and delta%(q**3)==0
                    Q=q**3
                    t=2
                    while delta%Q==0:
                        w=v*Q
                        if w%squares in lower and valid(w*P):
                            z=pow(w,-1,P)
                            digits=[]
                            for _ in range(n-1):
                                z,d=divmod(z,squares)
                                digits.append(d)
                                if sum(digits)>A: break
                            if z==0 and f<=sum(digits)<=A:
                                assert len(digits)==n-1
                                yield a,b,sign,n,tuple(digits),t
                        Q*=q*q
                        t+=1

def main():
    total=points=survivors=0
    for name,p,A,f,q,J,lo,hi in inputs():
        first=sorted(rectangles(p,A,f,q,J,lo,hi))
        second=sorted(sparse76.few(p,A,f,q,J,lo,hi))
        assert first==second,(name,p,A,f,q,J,lo,hi,first,second)
        total+=1
        points+=2*(hi[0]-lo[0])*(hi[1]-lo[1])
        survivors+=len(first)
        print(name,p,A,f,q or '-',sorted(J.items()),lo,hi,first)
    assert not list(dual((2,2),(44,80))) and not list(fewtwo79.both(5,7,2,2,(44,80),(2,2)))
    print('Both sums two, four fours, (2,2) to (44,80) empty')
    total+=1
    points+=2*42*78
    both=list(dual())
    assert both==[(83,23,1,5,3,2,2)] and list(fewtwo79.both(5,7,2,2))==[(83,23,1,7,2,(2,),3,(2,0))]
    print('Both sums two, ranks through 78',both)
    points+=2*(112-3)*(112-2)
    total+=1
    survivors+=len(both)
    print('Rectangles',total,'signed exponent pairs counted with multiplicity',points,
          'low candidates',survivors)

if __name__=='__main__':main()
