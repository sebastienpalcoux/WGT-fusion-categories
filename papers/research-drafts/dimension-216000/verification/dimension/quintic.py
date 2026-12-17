"""Principal phase moments for (p,L)=(5,6),(7,12).

Run python3 quintic.py. All divisions used for search bounds are integer.
A parameter tuple is (k_0,u_0, J,Q), where Q is the last diagonal entry
of the matrix of moments reduced modulo L^2 and where J lists (s_j,k_j,x_j,u_j).
An active row is (m,k,x,h) with h the list of inactive couplings.
An uncoupled orbit of weight m can be split into m identical rows.
"""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


def check(p, L, b2, b3):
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

    possible = [True]

    def low_sum(R):
        # Each inactive proper low degree is L*s. At p=5, s=1 is excluded.
        if R<0 or R%(2*L*L):
            return False
        T = R//(2*L*L)
        B = min(T, 2000)
        if B>=len(possible):
            possible.extend([False]*(B+1-len(possible)))
            for s in range(1+(p==5),isqrt(2*B//(r-1))+1):
                for n in range(1,isqrt(2*B//((r-1)*s*s))+1):
                    for a in (-1,1):
                        coin = s*s*n*(r*n+a)//2
                        for i in range(coin,B+1):
                            if possible[i-coin]:
                                possible[i] = True
        if T>B:
            m = (1+(p==5))**2*((r-1)//2)  # Smallest positive term
            assert all(possible[B-m+1:B+1])
            return True
        return possible[B]

    low = {a*x for x in degrees if x%L==0 and x>L*(p==5) for a in (-1,1)}

    def short_vectors(J,U,v0,R):
        # On the inactive proper low labels, an integral linear combination
        # of the middle columns, divided by p, may have squared norm 1 or 2.
        for coeff in product(range(-2,3),repeat=len(J)):
            b = sum(a*s*k for a,(s,k,x,u) in zip(coeff,J))
            if b%p:
                continue
            g = sum(s*a*a for a,(s,k,x,u) in zip(coeff,J)) - (b//p)**2
            if g>2:
                continue
            d = r*sum(a*s*v for a,(s,k,x,u),v in zip(coeff,J,U))-b//p
            t = sum(a*s*(x-k*v0) for a,(s,k,x,u) in zip(coeff,J))
            if t%p:
                return False
            t //= p
            if g==0:
                if d or t:
                    return False
            elif g==1:
                if d not in low or t%d or t*t*(r-1)>R:
                    return False
            elif g==2:
                if not any(d-y in low and t%gcd(y,d-y)==0 and
                           (t==0 or y*y*(r-1)<=R) for y in low):
                    return False
        return True

    @lru_cache(None)
    def phase(k0,u0,J,Q,sign,exact):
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
                        return rows+paths[0][2]
                    if any(A[j][j] for j in I):
                        continue
                    if E%f or E//f in (1,2,3,5,6,7):
                        continue
                    if (S+w-sign*k0-C)*(r-C)<k0*k0:
                        continue
                    if E:
                        return rows+paths[0][2]
                    # Exact values of u_j were checked when A_jj reached 0.
                    U = [(z//s-sign*x)//p for z,(s,k,x,u) in zip(X,J)]
                    for d,t,path in paths:
                        a = F+t-sign
                        if a%r or (a//r-u0)%L:
                            continue
                        v0 = a//r
                        if (k0*v0+p*sum(s*k*v for (s,k,x,u),v in zip(J,U))-1)%(L*g):
                            continue
                        q = v0+p*sum(s*x*v for (s,k,x,u),v in zip(J,U))
                        if (q-Q)%(L*L):
                            continue
                        R = D+d-r*(v0*v0+sum(s*v*v for (s,k,x,u),v in zip(J,U)))-sign*q
                        if low_sum(R) and short_vectors(J,U,v0,R):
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
                        (xx[j]-sign*s*b)%(p*s*b) or (xx[j]-sign*s*b-p*s*u)%(p*s*L))
                        for j,(s,a,b,u) in enumerate(J)):
                    continue
                result = rec(i,S+cost,D+m*x*x,F+m*k*x,c^(parity(x) if m%2 else 0),
                             star+bound,aa,xx,yy,rows+(row,))
                if result is not None:
                    return result
            return None
        return rec()

    counts = [0]*5
    for k0,u0,J,Q in parameters():
        args = (k0,u0%L,J,Q)
        counts[0] += 1
        for i,(exact,sign) in enumerate(product((False,True),(-1,1)),1):
            if phase(*args,sign,exact) is None:
                break
            counts[i] += 1
        else:
            print("unresolved",p,b2,b3,k0,u0,J,Q,phase(*args,-1,True),phase(*args,1,True))
    print((p,b2,b3),tuple(counts),flush=True)
    return tuple(counts)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert check(5,6,5,5)==(1588,288,90,45,0)
    assert check(5,6,6,4)==(1947,379,155,78,0)
    assert check(5,6,8,3)==(2742,726,309,171,0)
    assert check(7,12,6,4)==(2674,211,5,4,0)
