"""Four-row tests with one packet and one isolated sparse prime in {5,7}."""
from collections import defaultdict
from itertools import product
from math import gcd


def modulus(q,n,h):
    L = 16*27*q**h*gcd(*(r**n-1 for r in (2,3,q)))
    assert all(pow(r,a+n,L)==pow(r,a,L) for r,a in ((2,4),(3,3),(q,h)))
    assert L%35 == 0
    return L


def verify_case(p,q,sparse=True):
    shapes = [(3,q,p), (3,q,p,3,q)]
    n = 36
    L = modulus(q,n,1)
    assert L == 138181680
    base = {}
    for r in (3,q,p):
        odd,even = defaultdict(set),defaultdict(set)
        for s,i,u,v in product((-1,1),range(40) if r!=p else (0,),range(1,39) if r!=3 else (0,),
                              range(1,37) if r!=q else (0,)):
            x = (s*2**i*3**u*q**v*(p if r!=p else 1))%L
            if (x+1)%r == 0 or L%r:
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
        # A_3 has the full q-part, which has odd exponent at least 3.
        g = v[shape.index(3)][3]
        if sparse and (not g%2 or (g<h and g<3)):
            return False
        a,b=v[2][2:]
        if (a<3 and 2*3**a<=p) or (b<h and 2*q**b<=p):
            return False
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
        n1 = 252 if q==7 else 180
        extended = {w for v in retained for w in lift(shape,v,36,1,n1,2)}
        counts.append((len(rows),len(retained),len(extended)))
        if extended:
            for v in extended:
                last.update((shape,w) for w in lift(shape,v,n1,2,n1*q,3))
    if not sparse:
        return counts,last
    assert not last
    return counts

def verify():
    out = {(p,q):verify_case(p,q)
           for p in (7,11,13,17,19,23) for q in (5,7) if p!=q}
    assert out=={
        (7,5):[(8,1,0),(11,9,0)],
        (11,5):[(3,4,2),(7,2,0)],
        (11,7):[(5,1,0),(2,1,0)],
        (13,5):[(3,0,0),(4,0,0)],
        (13,7):[(1,1,0),(1,0,0)],
        (17,5):[(3,0,0),(7,15,0)],
        (17,7):[(1,1,0),(2,1,0)],
        (19,5):[(2,0,0),(14,3,0)],
        (19,7):[(3,0,0),(2,3,0)],
        (23,5):[(2,0,0),(6,0,0)],
        (23,7):[(1,1,1),(1,1,0)]}
    print("Six fours, one sparse prime",len(out),"pairs, survivors 0")

    out = {(p,q):verify_case(p,q,False)
           for p,q in ((11,5),(13,5),(17,5),(19,5),(23,5),(19,7),(23,7))}
    assert {k:c for k,(c,r) in out.items()}=={
        (11,5):[(3,4,2),(7,7,1)],
        (13,5):[(3,6,2),(4,15,1)],
        (17,5):[(3,0,0),(7,15,0)],
        (19,5):[(2,3,0),(14,51,0)],
        (23,5):[(2,0,0),(6,0,0)],
        (19,7):[(3,2,0),(2,3,0)],
        (23,7):[(1,1,1),(1,1,0)]}
    assert {k:r for k,(c,r) in out.items() if r}=={
        (11,5):{((3,5,11,3,5),((1,0,0,4),(1,0,6,0),(-1,0,4,2),(1,3,0,1),(1,4,2,0)))},
        (13,5):{((3,5,13,3,5),((-1,0,0,2),(1,0,5,0),(1,0,3,2),(-1,5,0,1),(1,2,3,0))),
                ((3,5,13),((-1,0,0,2),(-1,0,3,0),(1,0,3,2)))}
        }
    print("Six fours, one further prime",len(out),"pairs, final residues 3")

if __name__=="__main__":
    verify()
