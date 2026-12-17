"""Three packets at five, seven and q. Exact lifts and tensor moment tests."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod

from highq76 import lifted
from pairs import centered


@cache
def modulus(n):
    x, y = 2**n-1, 3**n-1
    a = b = 0
    while y%2 == 0:
        a += 1
        y //= 2
    while x%3 == 0:
        b += 1
        x //= 3
    return gcd(x,y)*2**a*3**b, a, b


def d(t, m=None):
    x, y, c = t
    if m is None:
        return 2**x*3**y*c
    return pow(2,x,m)*pow(3,y,m)*c % m


def k(t, p):
    return centered(-d(t,p),p)


def lift(rows, m, n, first=False):
    Z, a, b = modulus(m)
    if first:
        Z, a, b = 16*27*gcd(2**m-1,3**m-1), 4, 3
    M, u, v = modulus(n)
    assert M%Z == 0 and n%m == 0

    @cache
    def extensions(t):
        x, y, c = t
        out = []
        step = m if 2**a*3**y*(2**m-1)%Z == 0 else 3*m
        assert n%step == 0 and 2**a*3**y*(2**step-1)%Z == 0
        X = [x] if x < a else range(x,n+u,step)
        Y = [y] if y < b else range(y,n+v,m)
        for i, j in product(X,Y):
            w = (i,j,c)
            assert d(w,Z) == d(t,Z)
            out.append((w,k(w,5)*d(w,M)))
        return out

    out = set()
    for r in rows:
        A, B, C, D = sorted([extensions(t) for t in r], key=len)
        T = defaultdict(list)
        for (g,x),(h,y) in product(A,D):
            T[(x+y)%M].append((g,h))
        for (g,x),(h,y) in product(B,C):
            for i,j in T.get((1-x-y)%M,()):
                out.add(tuple(sorted((i,j,g,h))))
    return out


def bounded(q):
    if q == 13:
        return [((0,2,91),(1,4,13),(3,4,7),(6,0,91))]
    m, _, start = lifted(q)
    R = {tuple(sorted(r)) for sets in start for r in product(*sets)}
    chain = (144,432,1296,3888,11664,23328) if q == 17 else (108,324,972,2916,8748,26244)
    sizes = [len(R)]
    for i, n in enumerate(chain):
        R = lift(R,m,n,first=(i==0))
        m = n
        sizes.append(len(R))
    _, a, b = modulus(n)
    U = [min([d(t) for t in r if t[0]<a and t[1]<b] or [0]) for r in R]
    assert min(U) > 0 and max(U)**4 < 2**120 and n>=120
    short = sorted(r for r in R if max(max(t[:2]) for t in r)<120)
    print('q',q,'lifts',sizes,'thresholds',a,b,'max exact minimum',max(U),'short',len(short))
    assert all(sum(k(t,5)*d(t) for t in r)==1 for r in short)
    return short


def menus(q):
    for r in bounded(q):
        for a in range(max(2,max(t[0] for t in r)),120):
            for b in range(max(2,max(t[1] for t in r)),120):
                M = 35*q*2**a*3**b
                if M >= min(map(d,r))**4:
                    break
                for j in range(1,5 if q == 13 else 2):
                    if any(all((l*(M//p)+e)%p == 0 for p,l in ((5,1),(7,1),(q,j))) for e in (-1,1)):
                        yield r,a,b,j


def traces(r, p, s, a):
    for h in range(1,1<<len(r)):
        V = {i for i in range(len(r)) if h>>i&1}
        if max(r[i][s-2] for i in V)>a-(2 if s==2 else 1):
            continue
        if (sum(k(r[i],p)*d(r[i]) for i in V)-1)%s**a==0:
            yield V


def pool(r,i,h,T,P):
    u, v = r[i], r[h]
    g = gcd(d(u),d(v))
    J = prod(p for p in P if d(u)%p and d(v)%p)
    for s, A in zip((2,3), T):
        x, y = u[s-2], v[s-2]
        if (i in A and x>=y) or (h in A and y>=x):
            J *= s
    D = d(u)
    return range(D-D//g*J,-D,-(D//g*J))


def powers(C,D,X,p,M):
    for n in range(1,6):
        d0 = D**n
        h = d0 - sum(c*x**n for c,x in zip(C,X))
        if h<0 or h%(p*M) or (d0<M and h):
            return False
    return True


def rows5(r,i,P,T,M):
    assert len(set(r))==4
    C = [d(t)*k(t,5) for t in r]
    D = d(r[i])
    A = [pool(r,i,h,T,P) for h in range(4)]
    I = [h for h in range(4) if h!=i]
    assert prod(len(A[h]) for h in I)<10**6
    for Z in product(*(A[h] for h in I)):
        n = D-sum(C[h]*x for h,x in zip(I,Z))
        if n%C[i] or n//C[i] not in A[i]:
            continue
        X = list(Z)
        X.insert(i,n//C[i])
        if powers(C,D,X,5,M):
            yield tuple(X)


def first():
    rem = []
    for q in (13,17,19):
        L = list(menus(q))
        print('q',q,'menus',len(L),'indices and exponent pairs',[(j,a,b) for r,a,b,j in L])
        for r,a,b,j in L:
            M = 35*q*2**a*3**b
            if q==13:
                i = 1
            elif q==17:
                i = min(range(4),key=lambda h:d(r[h]))
            else:
                i = 0 if d(r[0])==399 else 3
            P = (5,7,q) if j==1 else (5,7)
            for T in product(traces(r,5,2,a),traces(r,5,3,b)):
                for X in rows5(r,i,P,T,M):
                    rem.append((q,j,a,b,X))
    assert rem == [(13,1,12,4,(666,426,546,486))]
    print('H5',rem)
    return rem[0][-1][1]

def seven():
    # Additional positions in H7 have degree divisible by 5.
    h = (1,4,13)
    A = []
    for t in product(range(13),range(5),(5,65)):
        x = d(t)
        v = max(2**t[0],3**t[1],5,gcd(13,x))
        if abs(k(t,7))>2 or abs(k(t,13))>3:
            continue
        if 2*x<=7*v or (x%13 and 2*x<=13*v):
            continue
        if 2*gcd(x,d(h))<=7:
            continue
        A.append(t)
    assert len(A)==60
    M = 455*2**12*3**4
    R = set()
    for n in (3,6):
        B = [t for t in A if n==3 or abs(k(t,7))==1]
        S = defaultdict(list)
        for X in combinations_with_replacement(B,2):
            S[sum(k(t,7)*d(t) for t in X)].append(X)
        for Z in combinations_with_replacement(B,n-3):
            c = 1-k(h,7)*d(h)-sum(k(t,7)*d(t) for t in Z)
            for Y in S.get(c,()):
                r = (h,*sorted(Y+Z))
                if sum(k(t,7)**2 for t in r)!=6:
                    continue
                if sum(k(t,13)*k(t,7) for t in r)!=-1 or sum(k(t,13)**2 for t in r)>11:
                    continue
                if any(2*gcd(d(s),d(t))<=7*(13 if d(s)%13 and d(t)%13 else 1)
                       for s,t in combinations(r,2)):
                    continue
                if n==6 and len(set(r))==6 and sum(k(t,7) for t in r):
                    continue
                if min(map(d,r))**n<=M:
                    continue
                R.add(r)
    return sorted(R)


def rows7(r,i,T,known,diagonal):
    # Meet the first, second and optional mixed sums exactly.
    M = 455*2**12*3**4
    D = d(r[i])
    assert r.count(r[i])==1 and D**2<M
    C = [k(t,7)*d(t) for t in r]
    A = []
    for h in range(len(r)):
        Y = pool(r,i,h,T,(7,13))
        if h in known:
            z,rem = divmod(known[h][i]*D, d(r[h]))
            if rem or z not in Y:
                return
            Y = [z]
        elif h==i==0:
            if diagonal not in Y:
                return
            Y = [diagonal]
        A.append((h,Y))
    A.sort(key=lambda t:len(t[1]), reverse=True)
    F, B = [], []
    for x in A:
        if prod(len(v) for h,v in B)<prod(len(v) for h,v in F):
            F,B = B,F
        F.append(x)

    def terms(W):
        for Y in product(*(v for h,v in W)):
            V = [(h,y) for (h,_),y in zip(W,Y)]
            L = [sum(C[h]*y for h,y in V),sum(C[h]*y*y for h,y in V)]
            L.extend(sum(C[h]*y*X[h] for h,y in V) for X in known.values())
            yield tuple(L),V

    target = [D,D**2]+[D*d(r[h]) for h in known]
    assert max(target)<M
    Z = defaultdict(list)
    for c,V in terms(B):
        Z[c].append(V)
    for c,W in terms(F):
        for V in Z.get(tuple(x-y for x,y in zip(target,c)),()):
            X = tuple(v for h,v in sorted(W+V))
            if powers(C,D,X,7,M):
                yield X


def verify():
    g = first()
    R = seven()
    print('H7 extensions by size',sorted(Counter(map(len,R)).items()))
    out = []
    for r in R:
        for T in product(traces(r,7,2,12),traces(r,7,3,4)):
            for X in rows7(r,0,T,{},g):
                out.append((r,T,X))
    print('Rows at 2106',len(out))
    assert len(out)==1
    r,T,X = out[0]
    assert tuple(map(d,r))==(2106,5265,42120,56160,5760,16640)
    assert X==(426,-1254,1434,1350,-1170,972)
    assert not list(rows7(r,4,T,{0:X},g))
    print('Rows at 5760 satisfying mixed sum with 2106',0)
    print('Three packet families 5,7,q excluded for all ranks.')


if __name__ == '__main__':
    verify()

