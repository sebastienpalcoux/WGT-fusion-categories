"""The support 2,5,7 with exponent five at seven.

Apply the first pass from quintic.py modulo 2800, then inspect every
surviving phase list and lift the first moments at period 120.
"""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


def verify():
    p,L,base,modulus=7,20,2,2800
    f,r=3,49
    assert 16*(2**60-1)%modulus==25*(5**12-1)%modulus==0
    degrees=sorted(set((base**i*5**j)%modulus for i in range(64) for j in range(14) if j or i>=3))
    ri=pow(r,-1,L)
    assert pow(p,4,L)==1
    assert len(degrees)==113
    units = [u for u in range(L*L) if gcd(u, L) == 1]

    def common(J):
        return gcd(L, *(x for s,k,x,u in J))

    def parameters():
        for k0 in range(1,r):
            if k0 % p == 0:
                continue
            pool = []
            for s,k,x in product(range(1,p+1), range(1-p,p), degrees):
                if s != p and (p-1) % s:
                    continue
                if not k or k0+s*k*k > r or (k-k0*x) % p:
                    continue
                if (p==5 and x in (3,4) and s%4) or gcd(k,L) != gcd(x,L):
                    continue
                for u in range(0,L,gcd(x,L)):
                    if s == p or s*(u-p*k) % L == 0:
                        pool.append((s,k,x,u))

            def multisets(J=(), start=0, energy=k0):
                yield J
                for i in range(start,len(pool)):
                    s,k,x,u = pool[i]
                    if energy+s*k*k <= r:
                        yield from multisets(J+(pool[i],), i, energy+s*k*k)

            for J in multisets():
                g = common(J)
                for u0 in units:
                    if any((x-k*u0) % L for s,k,x,u in J):
                        continue
                    if (k0*u0 + p*sum(s*k*u for s,k,x,u in J) - 1) % (L*g):
                        continue
                    V = u0+p*sum(s*x*u for s,k,x,u in J)
                    for Q in range(V%(L*g), L*L, L*g):
                        yield k0,u0,J,Q

    @lru_cache(None)
    def row_options(k0,u0,weights):
        result = []
        for m in (1,2,p):
            # c_j = t*h_j^2/s_j. If c_j=f then the row has no other couplings.
            def couplings(h=(), cost=0):
                if len(h) == len(weights):
                    if m==1 or any(h):
                        yield h
                    return
                s,u = weights[len(h)]
                for v in (0,1,-1,2,-2):
                    if (f*m*v) % s:
                        continue
                    c = f*m*v*v//s
                    if c>f or c+cost>=p:
                        continue
                    if c and cost and (c==f or any(m*w*w==weights[j][0]
                                                  for j,w in enumerate(h))):
                        continue
                    yield from couplings(h+(v,),cost+c)

            for h in couplings():
                adj = p*sum(w*u for w,(s,u) in zip(h,weights))
                for x,k in product(degrees,range(-isqrt(2*r),isqrt(2*r)+1)):
                    if k % p == 0 or (k-k0*x) % p or (x-k*u0-adj) % L:
                        continue
                    if m*k*k < 2*r:
                        result.append((m,k,x,h))
        return tuple(result)


    # The inherited parity bits concern p=5 only, so are zero here.
    def parity(x):
        return (x==3)+2*(x==4) if p==5 else 0

    @lru_cache(None)
    def tails(k0,u0,g):
        # All multisets of uncoupled primitive rows, indexed first by
        # sum k^2, then by the two residues and parity bits still needed.
        table = [{} for _ in range(2*r)]
        table[0][(0,0,0)] = [(0,0,())]
        for row in row_options(k0,u0,()):
            m,k,x,h = row
            for w in range(2*r-k*k):
                for (D,F,c),paths in table[w].items():
                    key = ((D+x*x)%(L*L),(F+k*x)%(g*L),c^parity(x))
                    table[w+k*k].setdefault(key,[]).extend(
                        (d+x*x,q+k*x,v+(row,)) for d,q,v in paths)
        return table

    @lru_cache(None)
    def phase(k0,u0,J,Q,sign,exact,collect=False):
        survivors = defaultdict(list)
        # The exact second pass is only used when p divides no s_j.
        if exact:
            assert all(s==1 for s,k,x,u in J)
            assert all(s%p for s,k,x,u in J)
        g = common(J)
        I = range(len(J))
        Z = (0,)*len(J)
        diag = tuple(tuple(s if i==j else 0 for i in I)
                     for j,(s,k,x,u) in enumerate(J))
        N = r+sign*k0
        C = sum(s*k*k for s,k,x,u in J)
        # Targets for S=sum m k^2, D=sum m x^2, F=sum m k x.
        goalS = (k0*k0+r*C+sign*r*k0)*pow(r,-1,g*g)
        goalD = (1+r*sum(s*x*x for s,k,x,u in J)+sign*r*Q)*pow(r,-1,L*L)
        goalF = (k0+r*sum(s*k*x for s,k,x,u in J)+sign*r)*pow(r,-1,g*L)
        # Mixed entries. Use ri=r^(-1) modulo L, which need not equal one.
        B = tuple(sign*s*k for s,k,x,u in J)
        goalX = tuple(s*(ri*k+sign*x) for s,k,x,u in J)
        goalY = tuple(s*k*(ri*k0+sign) for s,k,x,u in J)
        rest = tails(k0%p,u0,g)
        options,seen = [],set()
        weights = tuple((s,u) for s,k,x,u in J)
        for row in row_options(k0%p,u0,weights):
            m,k,x,h = row
            cost = m*k*k
            bound = m*(k-sign*sum(w*v[1] for w,v in zip(h,J)))**2
            if not any(h) or cost>N or bound>N-C:
                continue
            key = (m,k,h,x*x%(L*L),k*x%(g*L),x%L,parity(x))
            if not exact and key in seen:
                continue
            seen.add(key)
            options.append((row,cost,bound))
        options.sort(key=lambda t:t[1],reverse=True)

        def rec(start=0,S=0,D=0,F=0,c=0,star=0,A=diag,X=Z,Y=Z,rows=()):
            # Complete a coupled prefix with any uncoupled tail.
            if all((X[j]-goalX[j])%L==0 and (Y[j]-goalY[j])%g==0 for j in I):
                key = ((goalD-D)%(L*L),(goalF-F)%(g*L),c)
                cap = min(N-S,N-C-star)
                for w in range((goalS-S)%(g*g),cap+1,g*g):
                    if key not in rest[w]:
                        continue
                    E = N-S-w
                    if any((Y[j]-B[j])**2>E*A[j][j] for j in I):
                        continue
                    paths = rest[w][key]
                    if not exact:
                        return rows+paths[0][2]
                    # Additional null vectors with nonzero low residue.
                    if E and star+w==N-C and (k0-sign*C)%p:
                        continue
                    if E and any(A[j][j] and (B[j]-Y[j])**2==E*A[j][j] and
                            (A[j][j]*k0-(B[j]-Y[j])*J[j][0]*J[j][1])%p for j in I):
                        continue
                    sat = E==0 or any(A[j][j]==0 for j in I)
                    if not sat:
                        if collect:
                            survivors[None].append((rows,paths[0][2]))
                            continue
                        return True
                    if any(A[j][j] for j in I):
                        continue
                    if collect:
                        survivors[E].extend((rows,path) for d,t,path in paths)
                    else:
                        return True
            # Add a coupled row and test the remaining diagonal and minors.
            for i in range(start,len(options)):
                row,cost,bound = options[i]
                m,k,x,h = row
                if S+cost>N or star+bound>N-C:
                    continue
                if any(m*h[j]**2>A[j][j] for j in I):
                    continue
                aa = tuple(tuple(A[j][l]-m*h[j]*h[l] for l in I) for j in I)
                if any(aa[j][l]**2>aa[j][j]*aa[l][l] for j in I for l in range(j)):
                    continue
                xx = tuple(X[j]+m*h[j]*x for j in I)
                yy = tuple(Y[j]+m*h[j]*k for j in I)
                if any((yy[j]-B[j])**2>(N-S-cost)*aa[j][j] for j in I):
                    continue
                # Zero diagonal means X_j and Y_j can no longer change.
                if any(aa[j][j]==0 and ((xx[j]-goalX[j])%L or (yy[j]-goalY[j])%g)
                       for j in I):
                    continue
                result = rec(i,S+cost,D+m*x*x,F+m*k*x,c^(parity(x) if m%2 else 0),
                             star+bound,aa,xx,yy,rows+(row,))
                if result is not None:
                    return result
            return None
        result = rec()
        return survivors if collect else result

    counts = [0]*3
    seen = set()
    singular, empty = [], []
    for k0,u0,J,Q in parameters():
        args = (k0,u0%L,J,Q)
        if args in seen:
            continue
        seen.add(args)
        counts[0] += 1
        for i,sign in enumerate((-1,1),1):
            if phase(*args,sign,False) is None:
                break
            counts[i] += 1
        else:
            assert all(s==1 and u for s,k,x,u in J)
            left,right = (phase(*args,sign,True,True) for sign in (-1,1))
            assert set(right)=={0} and set(left)<={None,0}
            if not J:
                assert set(left)=={0}
                empty.append((left[0],right[0]))
                continue
            for lists in (left.get(0,[]),right[0]):
                for rows,path in lists:
                    assert len(rows)==len(J)
                    assert all(m==1 and sum(abs(v) for v in h)==1 for m,k,x,h in rows)
                    assert all(sum(abs(row[3][j]) for row in rows)==1 for j in range(len(J)))
            # Two saturated lists are excluded by the consecutive integer argument.
            if None in left:
                assert k0+sum(s*k*k for s,k,x,u in J)==49
                singular.extend((k0,J,rows,path) for rows,path in right[0])
    print("Projection mod",modulus,"counts",tuple(counts))
    assert counts==[2231,170,40] and len(empty)==1

    n = 120
    T = 32*25*gcd(2**n-1,5**n-1)
    assert (32*(2**n-1))%T==(25*(5**n-1))%T==T%modulus==0
    preimages = defaultdict(set)
    for i,j in product(range(5+n),range(2+n)):
        if not j and i<3:
            continue
        x = (2**i*5**j)%T
        preimages[x%modulus].add(x)
    assert sorted(preimages)==degrees

    def sums(terms):
        values = {0}
        for k,x in terms:
            values = {(a+k*y)%T for a in values for y in preimages[x]}
        return values

    left,right = empty[0]
    sets = []
    for lists,sign in ((left,-1),(right,1)):
        values = set()
        for rows,path in lists:
            assert not rows
            values.update((a-sign)%T for a in sums([(m*k,x) for m,k,x,h in path])
                          if (a-sign)%gcd(T,49)==0)
        sets.append(values)
    print("Lift mod",T,"without inactive high orbits",len(sets[0]),len(sets[1]),
          "common",len(sets[0]&sets[1]))
    assert [len(a) for a in sets]==[28,110] and not sets[0]&sets[1]

    cases = Counter()
    for k0,J,rows,path in singular:
        terms = [(-2*s*k,x) for s,k,x,u in J]
        terms.extend((m*(k+sum(c*v[1] for c,v in zip(h,J))),x) for m,k,x,h in rows)
        terms.extend((m*k,x) for m,k,x,h in path)
        # Balance the products of the numbers of choices for two partial sums.
        a,b = [],[]
        na = nb = 1
        for term in sorted(terms,key=lambda t:len(preimages[t[1]]),reverse=True):
            w = len(preimages[term[1]])
            if na<=nb:
                a.append(term)
                na *= w
            else:
                b.append(term)
                nb *= w
        A,B = sums(a),sums(b)
        assert all((2-x)%T not in B for x in A)
        cases[k0] += 1
    print("Singular plus lists by vacuum entry",sorted(cases.items()),"matches",0)
    assert cases=={8:150,24:42,33:25}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    verify()
