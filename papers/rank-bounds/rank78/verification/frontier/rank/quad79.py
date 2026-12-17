"""Mixed 2 and 5 with four fours and a seven-packet.
The lifts through the set 'last' are taken from fourmix74.py.
"""
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product,combinations
from math import gcd


def modulus(q,n,h):
    L = 16*27*q**h*gcd(*(r**n-1 for r in (2,3,q)))
    assert all(pow(r,a+n,L)==pow(r,a,L) for r,a in ((2,4),(3,3),(q,h)))
    assert L%35 == 0
    return L


def verify_case(p):
    assert p == 7
    q = 35//p
    shapes = [(3,q,p), (3,q,p,3,q), (3,p,q,3,p), (q,p,3,q,p)]
    n = 36
    L = modulus(q,n,1)
    assert L == 138181680
    base = {}
    for r in (3,q,p):
        odd,even = defaultdict(set),defaultdict(set)
        for s,i,u,v in product((-1,1),range(40),range(1,39) if r!=3 else (0,),
                              range(1,37) if r!=q else (0,)):
            if r==p==7 and not i and u==1:
                continue
            x = (s*2**i*3**u*q**v*(p if r!=p else 1))%L
            if (x+1)%r == 0:
                (even if i else odd)[x].add((s,i,u,v))
        base[r] = odd,even

    def rowlist(seq):
        A,B,C = seq[:3]
        if len(seq)==3:
            for a,b in product(A,B):
                c = (-1-a-b)%L
                if c in C:
                    yield a,b,c
            return
        E,F = seq[3:]
        if len(A)*len(E)+len(B)*len(F) < len(C)*len(E):
            pairs = defaultdict(list)
            for b,f in product(B,F):
                pairs[(b-f)%L].append((b,f))
            for a,e in product(A,E):
                for b,f in pairs.get((a-e)%L,()):
                    c = (-1-e-f)%L
                    if c in C:
                        yield a,b,c,e,f
        else:
            for c,e in product(C,E):
                f = (-1-e-c)%L
                if f not in F:
                    continue
                for a in A:
                    b = (f+a-e)%L
                    if b in B:
                        yield a,b,c,e,f

    def admissible(shape,row,v,h):
        # The same subset outside P_3 in both relations.
        U = 27 if any(entry[2]>=3 for entry in v) else 9
        for mask in product((0,1),repeat=len(shape)):
            if not mask[shape.index(q)] or any(m and r==3 for m,r in zip(mask,shape)):
                continue
            z = [x*m for x,m in zip(row,mask)]
            if len(z)==3:
                if sum(z)%U==0:
                    return True
            elif (z[2]+z[3]+z[4])%U==0 and (z[0]-z[1]-z[3]+z[4])%U==0:
                return True
        return False

    def lift(shape,v,old,oldh,n,h):
        L1 = modulus(q,n,h)
        assert n%old==0 and h>=oldh
        assert L1%modulus(q,old,oldh)==0
        def expand(r,x):
            s,i,u,w = x
            def choices(a,threshold,new):
                return (a,) if a<threshold else range(a,n+new,old)
            out = defaultdict(set)
            for I,U,W in product(choices(i,4,4),choices(u,3,3),choices(w,oldh,h)):
                d = s*pow(2,I,L1)*pow(3,U,L1)*pow(q,W,L1)*(p if r!=p else 1)
                out[d%L1].add((s,I,U,W))
            return out
        seq = [expand(r,x) for r,x in zip(shape,v)]
        A,B,C = seq[:3]
        def rows():
            if len(shape)==3:
                for a,b in product(A,B):
                    c = (-1-a-b)%L1
                    if c in C:
                        yield a,b,c
            else:
                for e,f in product(seq[3],seq[4]):
                    c = (-1-e-f)%L1
                    if c in C:
                        for a in A:
                            b = (f+a-e)%L1
                            if b in B:
                                yield a,b,c,e,f
        for row in rows():
            for w in product(*(d[x] for d,x in zip(seq,row))):
                if admissible(shape,row,w,h):
                    yield w

    counts = []
    last = set()
    for shape in shapes:
        seq = [base[r][i>=3] for i,r in enumerate(shape)]
        rows = set(rowlist(seq))
        retained = set()
        for row in rows:
            for v in product(*(d[x] for d,x in zip(seq,row))):
                if admissible(shape,row,v,1):
                    retained.add(v)
        n1 = 252 if p==5 else 180
        extended = {w for v in retained for w in lift(shape,v,36,1,n1,2)}
        counts.append((len(rows),len(retained),len(extended)))
        if p==5:
            last.update((shape,w) for w in extended)
        if p==7:
            for v in extended:
                last.update((shape,w) for w in lift(shape,v,180,2,900,3))

    assert len(last)==19
    exact=[(shape,values) for shape,values in last if all(v[3]<=2 for v in values)]
    assert len(exact)==7
    accepted=[]
    for shape,values in exact:
        terms=[s*2**i*3**u*5**j*(7 if r!=7 else 1)
               for r,(s,i,u,j) in zip(shape,values)]
        for m in product((0,1),repeat=len(terms)):
            if not m[shape.index(3)]:continue
            if any((flag and r==5) or (not flag and v[3]==2)
                   for v,r,flag in zip(values,shape,m)):continue
            z=[x*flag for x,flag in zip(terms,m)]
            if len(z)==3:
                if sum(z)%25:continue
            elif (z[2]+z[3]+z[4])%25 or (z[0]-z[1]-z[3]+z[4])%25:
                continue
            accepted.append((shape,terms,m))
    print('Five exponent two',len(last),len(exact),accepted)
    assert accepted==[((3,7,5,3,7),[-175,-225,189,-70,-120],(1,1,0,0,0))]


w=F(1,64)
def c(b):
    return w-F(1,b*b)

def counts():
    assert F(7,4)+F(1,36)+(F(1,25)+F(1,81)+F(1,625))/4+F(1,1575**2)<F(2,3)+F(18,16)
    assert F(1,9)+F(1,25)+F(4,5)+F(2,1575)<1
    assert F(1,5)+F(1,9)+F(1,25)<F(1,2)
    e=c(6)+c(18)
    R=F(4,16)+F(1,7)+66*w+F(1,6300**2)-1
    R-=c(56)+c(189)+c(350)+c(36)+c(100)
    R0,R1=R-3*c(42),R-2*c(42)-c(630)-2*c(6)
    D=F(306872,10**6)
    assert R0<F('0.302035') and R1<F('0.325776')
    assert max(R1-4*c(12),R1-c(150)-3*e-2*c(18))<F('0.292')
    assert max(R0,R1-4*e-2*c(12))<D
    print('Initial allowances',R0,R1)
    assert 10*c(25)+8*(c(10)+c(50))==F('0.30705')>D
    assert 4*(2*(c(10)+c(30))+2*c(15))>8*(c(10)+c(50))
    assert 10*min(3*c(15),2*c(10)+2*c(30))>D

    assert D/4==F('0.076718')
    assert min(4*c(20)+3*c(15),4*c(30)+2*c(15),
        4*(c(10)+c(30)), c(10)+3*c(30)+3*c(15),
        2*(c(10)+c(30))+2*c(15)+c(45))>D/4
    assert c(150)-c(12)>c(10) and c(30)-c(12)>c(10)
    assert F(1,180**2)+F(1,2500**2)<F(1,6*40**2)
    assert D-c(10)==F('0.301247')
    assert D/4<min(6*c(20),5*c(125),3*c(50)+c(250)+c(125),
                        4*c(80)+c(125),4*c(100)+c(125))
    for B in (20,40):
        assert 4*(F(3,(5*B)**2)+F(1,125**2))<F(1,B**2)
    assert D-3*c(10)<F('0.29')
    assert c(10)+c(20)>3*c(10)
    assert (D-c(10))/4<F('0.075312')<min(4*c(40)+c(125),c(20)+2*c(100)+c(250)+c(500))
    assert (25+3)**2<2*25**2+14
    assert 18*c(20)+4*(c(10)+c(50))>R0
    assert 16*(c(10)+c(50))>R0


    for l,L,upper in [(16,16*c(50),F('0.0101')),
                  (20,16*c(20)+4*c(25),F('-0.002')),
                  (24,8*(c(10)+c(50))+8*c(20),F('-0.007'))]:
        cases=[]
        for s in range(30):
            n=58-l-2*s-2*(s%2)
            h=(s+3)//4
            for overlap in range(1+(h>0)):
                m=h if not overlap else max(1,h-1)
                if n<m:continue
                cost=L+s*e+2*(s%2)*c(18)+m*c(12)+max(0,n-m-3)*c(9)
                cost+=overlap*(c(150)-c(12))
                cases.append((R0-cost,s,overlap))
        print('Small dyadic count',l,*max(cases))
        assert max(cases)[0]<upper
    assert min(c(50)-c(9),2*(c(150)-c(12)))>F('0.0101')
    assert sum(F(1,a*a) for a in (3,18,10,15))<F(1,6)

def final_lifts():
    assert 78<9**2 and 8**5<3**10 and 5**5<3**8
    checked=0
    for H in range(2,26):
        g=2*H-1
        for A,j in product(range(2,H+1),[0]+list(range(2,H+1))):
            if max(A,j)!=H:continue
            k=(25**(H-1)+25**(H-A))//2
            if j:k+=25**(H-j)
            assert k%5

            modulus=5**(g-1)
            for a,eps in product((2,3),(-1,1)):
                A7=2**a*5**g%7
                Ak=2**a*7*k
                bpow=3
                for b in range(2,10+8*g):
                    bpow*=3
                    if 7*bpow>=2**(5*a)*5**(5*g):break
                    if (bpow*A7+eps)%7:continue
                    checked+=1
                    assert (bpow*Ak+eps)%modulus
    print('Tests after seven and size', checked)
    residues={1}
    for i in range(26):
        residues.update(x%5**50 for x in (1+2*25**i,25**i+2))
    all_b=[]
    for a,xi,J in product((2,3),(-1,1),sorted(residues)):
        h=0
        for i in range(1,51):
            d=1 if i==1 else 4*5**(i-2)
            possible=[h+k*d for k in range(4 if i==1 else 5)
                      if (7*2**(a-1)*J*pow(3,h+k*d,5**i)+xi)%5**i==0]
            assert len(possible)==1
            h=possible[0]
        assert h>2**79
        all_b.append((h,a,xi,J))
    print('Lifts through power 50',len(all_b),'least',min(all_b))

def verify():
    verify_case(7)
    counts()
    final_lifts()
    print('Seven-packet, four fours, dyadically mixed five excluded.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    verify()

