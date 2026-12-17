"""Seven-quintic family, extending the two-pass enumeration in quintic.py.

The bounded degrees now represent all powers of two and three modulo 1008.
At a saturated phase the higher high rows augment F and D with weight f.
Only if all degree parts are fixed do we use exact first moments in pass two.
The last surviving parameter choice is fully lifted at period 84.
"""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


def verify():
    p, L, b2, b3, modulus = 7, 12, 9, 13, 1008
    assert (pow(2,10,modulus),pow(3,14,modulus)) == (16,9)
    assert modulus%(p*L*L) == 0
    assert all(modulus%(p*s*L)==0 for s in (1,2,3,6))
    f, r = (p-1)//2, p*p
    degrees = [2**i * 3**j for i in range(b2+1) for j in range(b3+1)
               if (i or j >= 1+(p==7)) and (j or i >= 2+(p==7))]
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


    # The two bits count the degrees 15 and 20 modulo two in a single phase.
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
    def phase(k0,u0,J,Q,sign,exact,lift=False):
        survivors = []
        # The exact second pass is only used when p divides no s_j.
        if exact:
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
        # Mixed terms with the inactive columns. Here r=1 modulo L.
        B = tuple(sign*s*k for s,k,x,u in J)
        goalX = tuple(s*(k+sign*x) for s,k,x,u in J)
        goalY = tuple(s*k*(k0+sign) for s,k,x,u in J)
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
                    sat = E==0 or any(A[j][j]==0 for j in I)
                    if not sat:
                        assert not lift
                        return rows+paths[0][2]
                    if any(A[j][j] for j in I):
                        continue
                    if E%f or E//f in (1,2,3,5,6,7):
                        continue
                    if (S+w-sign*k0-C)*(r-C)<k0*k0:
                        continue

                    # All higher orbits are high and uncoupled.
                    # Split fp*m labels into m equal copies with factor f.
                    if E:
                        paths = [(d+f*y,t+f*z,path+extra) for d,t,path in paths
                                 for values in rest[E//f].values() for y,z,extra in values]
                    U = [(z//s-sign*x)//p for z,(s,k,x,u) in zip(X,J)]
                    for d,t,path in paths:
                        a = F+t-sign
                        if (a-r*u0)%gcd(r*L,modulus):
                            continue
                        fixed = not (any(x%9==0 or x%16==0 for m,k,x,h in rows+path)
                                     or any(x%9==0 or x%16==0 for s,k,x,u in J))
                        if fixed:
                            if a%r or (a//r-u0)%L:
                                continue
                            v0 = a//r
                            if (k0*v0+p*sum(s*k*v for (s,k,x,u),v in zip(J,U))-1)%(L*g):
                                continue
                            q = v0+p*sum(s*x*v for (s,k,x,u),v in zip(J,U))
                            if (q-Q)%(L*L):
                                continue
                        if lift:
                            assert E==0 and not J and not rows
                            assert all(m==1 and not h for m,k,x,h in path)
                            survivors.append(tuple((k,x) for m,k,x,h in path))
                        else:
                            return rows+path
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
                if exact and any(aa[j][j]==0 and (
                        (xx[j]-sign*s*b)%gcd(p*s*b,modulus) or (xx[j]-sign*s*b-p*s*u)%(p*s*L))
                        for j,(s,a,b,u) in enumerate(J)):
                    continue
                result = rec(i,S+cost,D+m*x*x,F+m*k*x,c^(parity(x) if m%2 else 0),
                             star+bound,aa,xx,yy,rows+(row,))
                if result is not None:
                    return result
            return None
        result = rec()
        return tuple(survivors) if lift else result

    counts = [0]*5
    left = []
    for k0,u0,J,Q in parameters():
        args = (k0,u0%L,J,Q)
        counts[0] += 1
        for i,(exact,sign) in enumerate(product((False,True),(-1,1)),1):
            if phase(*args,sign,exact) is None:
                break
            counts[i] += 1
        else:
            left.append((k0,u0,J,Q))
    print("Projection mod",modulus,"counts",tuple(counts),"remaining",left)
    assert counts == [42923,5835,113,17,1]
    assert left == [(31,79,(),79)]

    # Match r*u0=F-sign simultaneously at the two remaining phases.
    n = 84
    T = 16*9*gcd(2**n-1,3**n-1)
    assert T == 571924080 and T%(r*L)==0
    assert (16*(2**n-1))%T==0 and (9*(3**n-1))%T==0

    def lifts(x):
        values = {x}
        for g,threshold,step in ((2,16,6),(3,9,12)):
            if x%threshold==0:
                values = {y*pow(g,a,T)%T for y in values for a in range(0,n,step)}
        return values

    k0,u0,J,Q = left[0]
    sets = []
    for sign in (-1,1):
        paths = phase(k0,u0%L,J,Q,sign,True,True)
        values = set()
        for path in paths:
            sums = {-sign}
            for k,x in path:
                sums = {(a+k*y)%T for a in sums for y in lifts(x)}
            values.update(a for a in sums if (a-r*u0)%(r*L)==0)
        print("Sign",sign,"projected phase lists",len(paths),
              "lifted first moments mod",T,len(values))
        sets.append(values)
    assert [len(a) for a in sets]==[15,1132]
    assert not sets[0]&sets[1]
    print("Common first moments",0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    verify()
