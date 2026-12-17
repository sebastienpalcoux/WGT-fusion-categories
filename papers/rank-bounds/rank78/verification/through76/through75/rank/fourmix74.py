"""Four-row tests with one packet and one dyadically mixed prime in {5,7}."""
from collections import Counter,defaultdict
from itertools import product,combinations
from math import gcd


def modulus(q,n,h):
    L = 16*27*q**h*gcd(*(r**n-1 for r in (2,3,q)))
    assert all(pow(r,a+n,L)==pow(r,a,L) for r,a in ((2,4),(3,3),(q,h)))
    assert L%35 == 0
    return L


def verify_case(p):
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
    def trace_q(shape,v,mask):
        # A set cut out by the complement of P_q.
        # If nonempty and any exponent is not maximal, the leading
        # q-adic units at the least valuation must cancel.
        def check(coeff):
            T=[i for i,k in enumerate(coeff) if k]
            if not T:
                return True
            h=3 if p==7 else 2
            if all(v[i][3]>=h and v[i][3]%2==1 for i in T):
                return True
            # Representatives of equal exponents are equal and, after
            # division by the q-part, give units modulo q.
            for m in {v[i][3] for i in T}:
                if any(v[i][3]<min(m,h) for i in T):
                    continue
                A=[i for i in T if v[i][3]==m]
                for k in range(2,len(A)+1):
                    for pos in combinations(A,k):
                        value=0
                        for i in pos:
                            s,a,b,c=v[i]
                            value+=coeff[i]*s*pow(2,a,q)*pow(3,b,q)*(p if shape[i]!=p else 1)
                        if value%q==0:
                            return True
            return False
        if len(shape)==3:
            return check(mask)
        a,b,c,d,e=mask
        return check((0,0,c,d,e)) and check((a,-b,0,-d,e))

    final={(shape,v,mask) for shape,v in last
           for mask in product((0,1),repeat=len(shape))
           if mask[shape.index(3)] and all(not x or r!=q for x,r in zip(mask,shape))
           and trace_q(shape,v,mask)}
    print("Four rows, mixed pair, packet",p," counts",counts,len(last),len(final))
    if p==7:
        assert counts==[(5,10,3),(7,18,2),(11,32,6),(15,171,13)]
        assert len(last)==19
        assert final=={((3,7,5,3,7),((1,0,0,3),(-1,0,2,2),(-1,0,5,0),
                  (1,3,0,2),(1,2,1,2)),(1,0,0,0,0))}
    else:
        assert counts==[(4,2,2),(7,3,2),(13,3,2),(10,8,2)]
        assert len(last)==8
        if final:print(final)
        assert not final

def verify():
    verify_case(5)
    verify_case(7)

if __name__=="__main__":
    verify()

