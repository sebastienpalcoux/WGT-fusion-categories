"""Rank-eight dyadic blocks, signed intersections and their partners.

All numbers in this file are integers.  Local ternary matrices are
twice the matrices of 3 W_3 on neutral orbit means, repeated on rows
and columns.  In a ternary block the signed degrees are 3*a, and in
a dyadic block they are 4*r.
"""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product

T = [a for a in range(-19600, 19601) if abs(a) >= 4 and 19600 % a == 0]
P = {a for a in T if a%8 and (a%5 == 0 or a%7 == 0)}
D = [a for a in range(-11025, 11026) if abs(a)>1 and 11025%a == 0]

def ternary():
    """Signed neutral-orbit degrees, sizes, neutral and active rows."""
    for t in T:
        if t < 0 or t%35:
            continue
        opts = [a for a in T if t%a == 0 and (t//a-1)%3 == 0]
        for f in (3, 4):
            B = [[3*(i==j)-1 for i in range(f)] for j in range(f)]
            for deg in combinations_with_replacement(opts, f):
                if sum(deg) == (f-3)*t:
                    yield '6.'+str(f), deg, (1,)*f, B, t, (-1,)*f
    for u in T:
        if u < 0:
            continue
        for v,w in combinations_with_replacement(T,2):
            if (u-v)%(3*w) or (u-w)%(3*v) or (2*(v+w))%u:
                continue
            t = v+w-u
            if t in T and t%35 == 0:
                yield '9.5', (u,v,w), (1,2,2), \
                    ((1,2,2),(1,2,-1),(1,-1,2)), t, (1,-1,-1)
    for u in T:
        if u>0 and u%8 == 4:
            yield '9.3', (u,u), (1,2), ((1,2),(1,2)), None, None

def subsets(seq):
    for n in range(1,len(seq)+1):
        yield from combinations(seq,n)

def projected():
    """Choose R=P_2 intersected with the ternary block, in neutral orbits."""
    for kind,deg,width,B,t,row in ternary():
        n = len(deg)
        for sel in subsets([i for i in range(n) if deg[i] in P]):
            u = [sum(b[j]*deg[j] for j in sel) for b in B]
            if any(y%(x&-x) for x,y in zip(deg,u)):
                continue
            if len({u[i]//(deg[i]&-deg[i])%2 for i in sel})>1:
                continue
            if t and sum(row[j]*deg[j] for j in sel) % (t&-t):
                continue
            # Repeat on individual coordinates.
            O = [i for i in range(n) for _ in range(width[i])]
            Q = [[2*B[i][j]//width[j] for j in O] for i in O]
            R = tuple(j for j,i in enumerate(O) if i in sel)
            yield kind, [deg[i] for i in O], Q, O, R, [u[i] for i in O]

def intersections():
    for kind,a,Q,O,R,U in projected():
        n = len(a)
        available = [i for i in range(n) if i not in R and a[i]%8==4]
        for I in subsets(available):
            s = len(I)
            moving = any(O[i]==O[j] for i in I for j in available if j not in I)
            for eps in product((1,-1), repeat=s):
                sign = dict(zip(I,eps))
                if any(O[i]==O[j] and sign[i]!=sign[j] for i in I for j in I):
                    continue
                # h and b are r and (K_3 d_P)/9 on I in dyadic signs.
                h = tuple(sign[i]*3*a[i]//4 for i in I)
                b = tuple(sign[i]*U[i] for i in I)
                if len({x%4 for x in h})>1 or len({x%8 for x in b})>1:
                    continue
                Y = [sum(row[i]*sign[i] for i in I) for row in Q]
                # At R, (K_3 d_F)/d is even by vacuum comparison.
                if any(a[i]%8==4 and Y[i]%4 and (O.count(O[i])==1 or not moving)
                       for i in R):
                    continue
                if kind[0]=='9' and s==1 and any(a[i]%8==4 for i in R):
                    continue
                # Scalar data for Q, Q^2 and Q P Q.
                mu = {sign[i]*Y[i] for i in I}
                nu = {sign[i]*sum(Q[i][h0]*Y[h0] for h0 in range(n)) for i in I}
                c = {sign[i]*sum(Q[i][j]*Y[j] for j in R) for i in I}
                if len(mu)!=1 or len(nu)!=1 or len(c)!=1 or 0 in c:
                    continue
                sig = (mu.pop(),nu.pop(),c.pop(),moving)
                # k_R dot Y_R = -8*s*e, where 3*e is the signed ell sum.
                terms = []
                for i in R:
                    if O.index(O[i])!=i:
                        continue
                    t = a[i]&-a[i]
                    terms.append([k*O.count(O[i])*Y[i] for k in range(-11,12)
                                  if k%(2*t)==t])
                eabs = tuple(sorted({abs(sum(v)//(8*s)) for v in product(*terms)
                                     if sum(v)%(8*s)==0 and 0<abs(sum(v))<=32*s}))
                if not eabs:
                    continue
                # Every surviving nonzero contribution, and every block in
                # the final shape, has eigenvalue two on its R-part.
                if sum(b)%35 or sig[:3]==(4,28,8):
                    assert all(sum(Q[i][j]*Y[j] for j in R)==2*Y[i] for i in R)
                yield sig,eabs,kind,h,b,tuple(a),R,I,eps

def dyadic(f):
    """Increasing signed multisets with prescribed sum."""
    for t in D:
        if t<0 or t%105 or t%9==0:
            continue
        opts = [a for a in D if t%a==0 and (t//a+1)%4==0]
        def recur(r,lo,balance):
            k = f-len(r)
            if not k:
                if not balance:
                    yield r
                return
            if opts[-1]*k < balance:
                return
            for i in range(lo,len(opts)):
                a = opts[i]
                if k*a > balance:
                    break
                yield from recur(r+(a,),i,balance-a)
        for r in recur((),0,(4-f)*t):
            yield t,r

def data():
    partial = defaultdict(set)
    partners = defaultdict(set)
    how = defaultdict(set)
    counts = Counter()
    for sig,eabs,kind,h,b,a,R,I,eps in intersections():
        if sum(b)%35:
            counts[sig]+=1
            partial[min(h)].add((tuple(sorted(h)),sig,eabs,b))
        if sig[:3] != (4,28,8):
            continue
        # Every remaining high position has a partner in the same
        # ternary block, outside both dyadic blocks P and F.
        out = [i for i in range(len(a)) if i not in R and i not in I]
        assert (kind,len(I),len(R),len(out)) in {
            ('6.4',1,2,1), ('9.5',2,1,2)}
        assert all(a[j]%8==4 for j in out) and len(set(eps))==1
        if kind=='9.5':
            assert len({a[j] for j in out})==1 and len(set(h))==1
        for x,k in zip(h,b):
            y = 3*eps[0]*a[out[0]]//4
            partners[x].add((y,k%16))
            how[x,y].add((kind,tuple(sorted(abs(3*a[j]) for j in R))))
    print('nonzero local records',sorted(counts.items()))
    return partial,partners,how


def test(partial):
    # Omit arbitrarily many high coordinates while fitting the local
    # records. Their omitted contribution to the final sum is zero.
    def cover(H):
        if not H:
            yield ()
            return
        yield from cover(H[1:])
        for rec in partial[H[0]]:
            left = list(H)
            try:
                for x in rec[0]:
                    left.remove(x)
            except ValueError:
                continue
            for tail in cover(tuple(left)):
                yield (rec,)+tail

    for f in (4,6):
        cases = set()
        for t,r in dyadic(f):
            H = tuple(x for x in r if x%3==0)
            low = tuple(x for x in r if x%3)
            modulus = 16 if f==6 or len({abs(x) for x in r})==f else 8
            for J in subsets(low):
                if sum(J)%3 or sum(J)%35==0:
                    continue
                for recs in cover(H):
                    sigs = {rec[1] for rec in recs}
                    if len(sigs)!=1:
                        continue
                    sig = sigs.pop()
                    b = [z for rec in recs for z in rec[3]]
                    if len({z%modulus for z in b})!=1:
                        continue
                    for e in range(-4,5):
                        if e==0 or any(abs(e) not in rec[2] for rec in recs):
                            continue
                        if (3*e+9*sum(b))%35 or 4*e*e>=sig[2]*len(J):
                            continue
                        cases.add((t,r,J,e))
                        assert f==6 and len(J)==len(low) and len(J) in (2,3)
                        assert sig==(4,28,8,False)
        print('signed records',f,len(cases))

def paired(partners,how):
    D = defaultdict(set)
    for t,r in dyadic(6):
        for s in (1,-1):
            a = tuple(sorted(s*x for x in r))
            high = tuple(x for x in a if x%3==0)
            J = tuple(x for x in a if x%3)
            if len(J) not in (2,3) or sum(J)%3:
                continue
            D[high].add((s*t,a,J))
    answers = set()
    for H,records in D.items():
        for links in product(*(partners[x] for x in H)):
            if len({b for y,b in links})!=1:
                continue
            H2 = tuple(sorted(y for y,b in links))
            if H2 not in D:
                continue
            for (t,r,J),(t2,r2,J2) in product(records,D[H2]):
                if t<0 or sum(J)%35==0:
                    continue
                for e in range(-4,5):
                    if e==0 or e*e>=2*len(J):
                        continue
                    if (4*(sum(J)+sum(J2))-e)%35:
                        continue
                    pairs = tuple(sorted((x,y) for x,(y,b) in zip(H,links)))
                    answers.add((t,r,t2,r2,e,pairs))
    print('paired records')
    for result in sorted(answers):
        print(result)
        for edge in sorted(set(result[-1])):
            print('  ',edge,sorted(how[edge]))

if __name__=='__main__':
    partial,partners,how = data()
    test(partial)
    paired(partners,how)

