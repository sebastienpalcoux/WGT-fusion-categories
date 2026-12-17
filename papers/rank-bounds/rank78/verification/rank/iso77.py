"""Four-row tests with one packet and one isolated sparse prime at q=5,11,13."""
from collections import defaultdict
from itertools import product


from singleshort75 import modulus

def verify_case(p,q,n=60):
    shapes = [(3,q,p), (3,q,p,3,q), (3,p,q,3,p), (q,p,3,q,p)]
    L,H = modulus(q,n)
    assert L%p==0 and min(H.values())>0
    base = {}
    for r in (3,q,p):
        odd,even = defaultdict(set),defaultdict(set)
        for s,i,u,v in product((-1,1),range(n+H[2]),range(1,n+H[3]) if r!=3 else (0,),
                              range(1,n+H[q]) if r!=q else (0,)):
            if r==p and not i and (u<H[3] and 2*3**u<=p or v<H[q] and 2*q**v<=p):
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

    def admissible(shape,row,v,H):
        h=H[q]
        # A_3 has the full q-part, which has odd exponent at least 3.
        g = v[shape.index(3)][3]
        if not g%2 or (g<h and g<3):
            return False
        # The same subset outside P_3 in both relations.
        U = 27 if H[3]>=3 and any(entry[2]>=3 for entry in v) else 9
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

    def lift(shape,v,old,n):
        L1,V = modulus(q,n)
        L0,H = modulus(q,old)
        assert n%old==0 and all(V[t]>=a for t,a in H.items())
        assert L1%L0==0
        def expand(r,x):
            s,i,u,w = x
            def choices(a,threshold,new):
                return (a,) if a<threshold else range(a,n+new,old)
            out = defaultdict(set)
            for I,U,W in product(choices(i,H[2],V[2]),choices(u,H[3],V[3]),choices(w,H[q],V[q])):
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
                if any(r==p and not i and (u<V[3] and 2*3**u<=p or v<V[q] and 2*q**v<=p) for r,(s,i,u,v) in zip(shape,w)):continue
                if admissible(shape,row,w,V):
                    yield w

    counts = []
    last = set()
    for shape in shapes:
        seq = [base[r][i>=3] for i,r in enumerate(shape)]
        rows = set(rowlist(seq))
        retained = set()
        for row in rows:
            for v in product(*(d[x] for d,x in zip(seq,row))):
                if admissible(shape,row,v,H):
                    retained.add(v)
        sizes=[len(rows),len(retained)]
        old=n
        for t in (180,180*q,180*q*q):
            extended={w for v in retained for w in lift(shape,v,old,t)}
            sizes.append(len(extended))
            old=t;retained=extended
        counts.append(sizes)
        for w in retained:
            last.add((shape,w))
    print('Packet',p,'sparse',q,'initial period',n,'counts',counts)
    return counts,last

def verify():
    cases=[
        (5,11,60,[[2,2,2,0,0],[0,0,0,0,0],[7,3,0,0,0],[4,3,4,0,0]]),
        (11,5,60,[[1,1,2,0,0],[2,0,0,0,0],[4,10,0,0,0],[3,0,0,0,0]]),
        (5,13,36,[[0]*5 for _ in range(4)]),
        (13,5,36,[[3,0,0,0,0],[4,0,0,0,0],[6,9,2,1,1],[6,0,0,0,0]])]
    for p,q,n,expected in cases:
        counts,last=verify_case(p,q,n)
        assert counts==expected
        if p==13:
            assert last=={((3,13,5,3,13),((1,0,0,3),(1,0,3,2),(-1,0,3,0),
                                         (1,1,0,2),(-1,2,1,2)))}
            assert modulus(5,4500)[1][5]==4
        else:
            assert not last
    print('Final row at packet thirteen has forced five-parts 125 and 25, impossible.')

if __name__=='__main__':
    verify()
