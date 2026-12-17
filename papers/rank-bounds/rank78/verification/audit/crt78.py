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
import sparse76, six77, release

def inputs():
    # Upper bounds before imposing large-exponent charges.
    for p,q,J,f,A,u,v in six77.entries():
        if (p,q,J) in ((5,13,{7:2}),(7,0,{5:1,11:1}),(7,17,{5:1}),
                       (5,13,{7:1,11:1}),(5,11,{7:2,13:1})):
            A+=1
        assert f<=A
        yield 'six78',p,A,f,q,J,(3,2),(u,v)
    for p,q,J,f,A,u,v in (*release.CUTS,
           (5,11,{7:2},2,3,120,120),(5,13,{7:1},1,2,120,120),
           (13,0,{5:1,7:1},2,2,120,120),(7,17,{5:1},1,1,120,120)):
        yield 'mfour78',p,A,f,q,J,(2,2),(u,v)
    for m,f,A,a,b in ((0,1,1,9,59),(1,2,2,9,121),(2,2,2,9,121),(3,2,3,4,121)):
        yield 'smallm78-'+str(m),5,A,f,None,{7:1},(2,11),(a,b)
    for q,A in ((11,3),(13,2)):
        yield 'four6r78',5,A,2,q,{},(3,2),(112,112)
    for p,q,J,A in ((5,7,{13:1},1),(5,17,{7:1},1),(5,17,{7:2},2)):
        yield 'extsix78',p,A,1,q,J,(3,2),(112,112)
    for p,q,A,V in [(5,7,4,128),(5,11,3,36),(11,5,2,48)]:
        yield 'quad78crt',p,A,2,None,{q:1},(2,11),(3,V)
    for p,A,q in ((5,3,7),(7,2,5)):
        yield 'quad78crt',p,A,1,q,{},(2,2),(44,80)
    for p,A,J,U,V in ((13,1,{5:1,7:1},120,120),(13,1,{5:1,7:1,11:1},120,120),
                      (7,2,{5:1,13:1},118,128),(5,3,{7:1,13:1},4,182)):
        yield 'lowcrt78',p,A,1,None,J,(2,2),(U,V)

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
        if name=='smallm78-3':
            assert first==[(3,15,1,2,(3,),None)]
        else:
            assert not first or (name,p,q or 0,J)==('six78',7,0,{5:1,11:1})
        total+=1
        points+=2*(hi[0]-lo[0])*(hi[1]-lo[1])
        survivors+=len(first)
        print(name,p,A,f,q or '-',sorted(J.items()),lo,hi,first)
    assert survivors==4
    print('Rectangles',total,'signed exponent pairs counted with multiplicity',points,
          'low candidates',survivors)

if __name__=='__main__':main()
