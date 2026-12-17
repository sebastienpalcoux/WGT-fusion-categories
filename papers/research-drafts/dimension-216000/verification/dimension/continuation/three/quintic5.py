"""Principal quintic at five with unbounded ternary exponent.

Based on the two-pass enumeration in quintic.py. A degree part 2^i 3^j
uses its exact i and a representative j<14, reducing j>=6 modulo 8.
The saturation check augments F and D by the high rows above order five.
Paired saturated phases must agree on the higher cost and on u.
"""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


def verify():
    p, L, b2, b3, modulus = 5, 6, 12, 13, 2**5 * 3**6 * 5
    assert pow(3,14,modulus)==3**6
    assert modulus%(p*L*L) == 0
    assert all(modulus%(p*s*L)==0 for s in (1,2,4))

    def fixed(x):
        return x % 3**6 != 0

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

    def possible_coin(rows,path,X,J,sign,t,d):
        # t,d include the uncoupled and the higher terms.
        if any(not fixed(x) for m,k,x,h in path):
            return True
        movable = [i for i,(_,_,x,_) in enumerate(rows) if not fixed(x)]
        if len(movable)>1:
            return True
        varying = None
        if movable:
            m,k,x,h = rows[movable[0]]
            if sum(abs(v) for v in h)!=1:
                return True
            varying = next(j for j,v in enumerate(h) if v)
            if m!=J[varying][0]:
                return True
        if any(j!=varying and z%(s*xj) for j,(z,(s,k,xj,u)) in enumerate(zip(X,J))):
            return False

        def bound(w):
            val,ff = d,t
            for i,(m,k,x,h) in enumerate(rows):
                y = x+w if i in movable else x
                val += m*y*y
                ff += m*k*y
            val *= p+1
            for j,(z,(s,k,xj,u)) in enumerate(zip(X,J)):
                assert z%s==0
                y = z//s
                same = xj==abs(y)
                if j==varying:
                    y += w if y>0 else -w
                elif not fixed(xj):
                    same = True
                val -= (p+1)*s*y*y
                if y*sign>0:
                    val += s*y*y*((p+1) if same else 1)
                else:
                    val += s*sign*y*xj*(p+1)
            return r*val-(p+1)*ff*(ff-sign)

        v = bound(0)
        if v>=0:
            return True
        if not movable:
            return False
        first = bound(1)-v
        return first>0 or bound(2)-v>2*first

    # The inactive and higher proper low Gram matrix, modulo L^2.
    @lru_cache(None)
    def high_energy(k0,u0,J):
        C=sum(s*k*k for s,k,x,u in J)
        vacuum=k0*u0+p*sum(s*k*u for s,k,x,u in J)
        gram=r*((r-C)*u0*u0+r*sum(s*u*u for s,k,x,u in J))-vacuum*vacuum
        e=gram*pow(r*u0*u0,-1,L*L)%(L*L)
        return e if e<=r-k0-C and not e%f and e//f not in (1,2,3,5,6,7) else None

    @lru_cache(None)
    def phase(k0,u0,J,Q,sign,exact,collect=False):
        survivors = set()
        # The exact second pass is only used when p divides no s_j.
        if exact:
            assert all(s%p for s,k,x,u in J)
        g = common(J)
        I = range(len(J))
        Z = (0,)*len(J)
        diag = tuple(tuple(s if i==j else 0 for i in I)
                     for j,(s,k,x,u) in enumerate(J))
        e=0
        if exact:
            e=high_energy(k0,u0,J)
            if e is None:return None
        N = r+sign*k0-e
        C = sum(s*k*k for s,k,x,u in J)
        # N has the higher high contribution e removed in pass two.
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
            if any(m*h[j]*h[j]==s and k!=sign*h[j]*l for j,(s,l,b,y) in enumerate(J)):
                continue
            if exact and any(m*h[j]*h[j]==s and x%(abs(h[j])*(b&-b)) for j,(s,l,b,y) in enumerate(J)):
                continue
            if exact and any(m*h[j]*h[j]==s and fixed(x) and x%(abs(h[j])*b) for j,(s,l,b,y) in enumerate(J)):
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
                            survivors.add(None)
                            return True
                        return True
                    if any(A[j][j] for j in I):
                        continue
                    if E:
                        continue
                    E=e
                    if E%f or E//f in (1,2,3,5,6,7):
                        continue
                    if (S+w-sign*k0-C)*(r-C)<k0*k0:
                        continue

                    # All higher orbits are high and uncoupled.
                    # Split fp*m labels into m equal copies with factor f.
                    if E:
                        paths = [(d+f*y,t+f*z,path+extra) for d,t,path in paths
                                 for values in rest[E//f].values() for y,z,extra in values]
                    # Zj denotes p*s_j*u_j, computed modulo the projection.
                    Zj = tuple(z-sign*s*x for z,(s,k,x,u) in zip(X,J))
                    for d,t,path in paths:
                        a = F+t-sign
                        if (a-r*u0)%gcd(r*L,modulus):
                            continue
                        q0 = sum(x*z for z,(s,k,x,u) in zip(Zj,J))
                        v = sum(k*z for z,(s,k,x,u) in zip(Zj,J))
                        if (a+r*q0-r*Q)%(L*L) or (k0*a+r*v-r)%(L*g):
                            continue
                        if k0+C==r and (a+v-1-sum(s*k*x for s,k,x,u in J))%modulus:
                            continue
                        if not possible_coin(rows,path,X,J,sign,t,d):
                            continue
                        if (all(fixed(x) for m,k,x,h in rows+path)
                           and all(fixed(x) for s,k,x,u in J)):
                            if (a-r*u0)%(r*L):
                                continue
                            if any(z%(p*s*x) for z,(s,k,x,u) in zip(Zj,J)):
                                continue
                            R = D+d-r*((a//r)**2+sum(s*(z//(p*s))**2
                                                    for z,(s,k,x,u) in zip(Zj,J)))
                            R -= sign*(a//r+q0)
                            if not low_sum(R):
                                continue
                        if collect:
                            survivors.add((E,a%modulus,tuple(z%modulus for z in Zj)))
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
        return survivors if collect else result

    counts = [0]*6
    seen=set()
    for k0,u0,J,Q in parameters():
        args = (k0,u0%L,J,Q)
        if args in seen:continue
        seen.add(args)
        counts[0] += 1
        for i,(exact,sign) in enumerate(product((False,True),(-1,1)),1):
            if phase(*args,sign,exact) is None:
                break
            counts[i] += 1
        else:
            left = phase(*args,-1,True,True)
            right = phase(*args,1,True,True)
            assert left and right
            if None in left or None in right or left&right:
                print("Unresolved",k0,u0,J,Q,len(left),len(right),len(left&right))
                counts[-1] += 1
    print("Projection mod",modulus,"bounds",b2,b3,"counts",tuple(counts))
    assert counts==[4768,1327,617,262,4,0]



if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    verify()
