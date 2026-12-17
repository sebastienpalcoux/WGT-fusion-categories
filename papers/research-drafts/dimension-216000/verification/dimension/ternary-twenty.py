#!/usr/bin/env python3
"""Ternary test for a three-free principal fifth witness of degree 20. Python 3.9+, standard library, no input files.
Orbit compression adapted from Simple integral fusion categories, Part C
(checkcube3.py). This program starts from three signed row sums.
No central forgetful functor or induction object enters the test.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product, combinations
from math import gcd, lcm, isqrt


def psd(H):
    """Positive semidefiniteness by integer Schur complements."""
    from math import gcd
    a = [list(r) for r in H]
    while a:
        p = a[0][0]
        if p<0 or (p==0 and any(a[0])):
            return False
        if p==0:
            a = [r[1:] for r in a[1:]]
            continue
        b = [[p*y-r[0]*z for y,z in zip(r[1:],a[0][1:])] for r in a[1:]]
        g = gcd(*(x for r in b for x in r)) or 1
        a = [[x//g for x in r] for r in b]
    return True

def kernel(H):
    """An integral spanning family for the rational nullspace."""
    a = [list(map(Fraction,r)) for r in H]
    n = len(a[0])
    pivots = []
    for j in range(n):
        i = len(pivots)
        k = next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None:
            continue
        a[i],a[k] = a[k],a[i]
        a[i] = [z/a[i][j] for z in a[i]]
        for k in range(len(a)):
            if i!=k and a[k][j]:
                a[k] = [v-a[k][j]*u for u,v in zip(a[i],a[k])]
        pivots.append(j)
    for j in range(n):
        if j not in pivots:
            v = [Fraction(i==j) for i in range(n)]
            for r,i in enumerate(pivots):
                v[i] = -a[r][j]
            g = lcm(*(z.denominator for z in v))
            yield [int(g*z) for z in v]


def base(a):
    return 4 if a else 1


def cap(m,k):
    return (36-m*k*k)//9


def groups(sign, is_y):
    """Rows (a,k,u,count) with u = H a and total vacuum cost <= 35."""
    options = []
    for d in ((0,) if is_y else (2,4,8)):
        for k in (1,2,4,5):
            signed = d if (d-sign*k)%3==0 else -d
            a = (signed+2)%5-2
            limit = 2*(cap(base(a),k)-k%2)
            for u in range(-limit,limit+1):
                if (u-2*a+k)%5 == 0:
                    options.append((a,k,u))
    def choose(start,budget,seq):
        if seq:
            yield seq
        for i in range(start,len(options)):
            a,k,u = options[i]
            for m in range(base(a),budget//(k*k)+1,base(a)):
                yield from choose(i+1,budget-m*k*k,seq+((a,k,u,m),))
    yield from choose(0,35,())


def partial(sign,count):
    """Combine two lists using only quadratic and linear constraints."""
    by_cost = defaultdict(list)
    for y in groups(sign,True):
        cost = sum(n*k*k for a,k,u,n in y)
        by_cost[cost].append((y,sum(n*k for a,k,u,n in y),
                              sum(n*u for a,k,u,n in y),
                              sum(n*k*u for a,k,u,n in y),
                              sum(n*u*u for a,k,u,n in y)))
        count['Y'] += 1
    for x in groups(sign,False):
        count['X'] += 1
        kx = sum(n*k*k for a,k,u,n in x)
        ka = sum(n*k*a for a,k,u,n in x)
        aa = sum(n*a*a for a,k,u,n in x)
        au = sum(n*a*u for a,k,u,n in x)
        ku = sum(n*k*u for a,k,u,n in x)
        uu = sum(n*u*u for a,k,u,n in x)
        lower = sum(n*(k%2) for a,k,u,n in x)
        limit = sum(abs(a)*n*(cap(base(a),k)-(abs(u)+1)//2) for a,k,u,n in x)
        rem = 27-72*ka+1296*(2*aa-au)
        for A in range((rem+8)%25-8,27,25):
            if (A-sign)%3:
                continue
            h = A-9
            budget = (324-h*h)//9-kx
            if 3*budget < lower:
                continue
            for cost in range(max(1,(lower+2)//3),budget+1):
                for y,ky,bu,kuy,uuy in by_cost[cost]:
                    if (A+ky)%2 != 1 or (ka-bu)%2 or abs(bu)>limit:
                        continue
                    q = 324-h*h-9*(kx+cost)
                    r = 36*aa-ka*ka-9*(uu+uuy)
                    if r < 0 or q*r < (h*ka+9*(ku+kuy))**2:
                        continue
                    count['paired'] += 1
                    yield A,x,y


def step(a,i,j):
    return lcm(base(a),4//gcd(4,i),4//gcd(4,j))


@lru_cache(None)
def split(a,k,u,n,mask):
    """All refinements by i,j,v = signed sums on classes |a|=1, |a|=2, Y."""
    options = []
    for j in range(-3,4):
        i = u-2*j
        if (i and not (mask&1)) or (j and not (mask&2)):
            continue
        g = step(a,i,j)
        for v in range(-3,4):
            if (v-k)%2 == 0 and abs(i)+abs(j)+abs(v) <= cap(g,k):
                options.append((i,j,v,g))
    def choose(start,left,seq):
        if not left:
            yield seq
            return
        for z in range(start,len(options)):
            i,j,v,g = options[z]
            for m in range(g,left+1,g):
                yield from choose(z+1,left-m,seq+((a,k,i,j,v,m),))
    return tuple(choose(0,n,()))


def small_gram(A,S):
    """324 I - (T-9I)^2 on four inputs, with omitted output rows dropped."""
    d = [1,0,0,0]
    vac = [A-9,0,0,0]
    rows = [(1,vac)]
    for a,k,i,j,v,m in S:
        t = abs(a) or 3
        d[t] += m
        vac[t] += 3*m*k*(-1 if a<0 else 1)
        rows.append((m,[3*k,9*i,9*j,9*v]))
    return [[324*d[i]*(i==j)-sum(m*r[i]*r[j] for m,r in rows)
             for j in range(4)] for i in range(4)]


def profiles(sign,count):
    for A,x,y in partial(sign,count):
        mask = sum(set(abs(a) for a,k,u,n in x))
        L = [split(*row,mask) for row in x]
        R = [split(*row,mask) for row in y]
        if not all(L+R):
            continue
        mates = defaultdict(list)
        for pieces in product(*R):
            Y = sum(pieces,())
            if (27-A+sum((18-6*k-9*v)*m for a,k,i,j,v,m in Y))%4:
                continue
            mates[sum(i*m for a,k,i,j,v,m in Y),
                  sum(j*m for a,k,i,j,v,m in Y)].append(Y)
        for pieces in product(*L):
            X = sum(pieces,())
            if sum(m*a*j if abs(a)==1 else -m*a*i//2 for a,k,i,j,v,m in X):
                continue
            key = tuple(sum(m*a*v//t for a,k,i,j,v,m in X if abs(a)==t)
                        for t in (1,2))
            for Y in mates.get(key,()):
                count['tested'] += 1
                if psd(small_gram(A,X+Y)):
                    count['profiles'] += 1
                    yield A,X,Y



def forms(A,S,H):
    """Weighted forms for 18I +/- (T-9I)."""
    d = [1]+[s[-1] for s in S]
    M = [[A-9]+[3*m*k for a,k,i,j,v,m in S]]
    for row,(a,k,i,j,v,m) in zip(H,S):
        M.append([3*m*k]+[9*m*x for x in row])
    return tuple([[18*d[i]*(i==j)+sg*t for j,t in enumerate(r)]
                  for i,r in enumerate(M)] for sg in (-1,1))


def orbits(row,prev=1):
    a,k,i,j,v,n = row
    if not n:
        yield ()
        return
    g = step(a,i,j)
    for m in range(g,n+1,g):
        if m < prev or abs(i)+abs(j)+abs(v)>cap(m,k):
            continue
        for tail in orbits((a,k,i,j,v,n-m),m):
            yield ((a,k,i,j,v,m),)+tail


def graphs(A,S):
    """Integral H with prescribed sums. Finish one row at a time."""
    n = len(S)
    m = [s[-1] for s in S]
    sg = [1 if s[0]>=0 else -1 for s in S]
    col = [(abs(s[0]) or 3)-1 for s in S]
    rem = [cap(s[-1],s[1]) for s in S]
    need = [list(s[2:5]) for s in S]
    H = [[0]*n for _ in S]
    def rec(q):
        if q == n:
            yield tuple(map(tuple,H))
            return
        J = []
        for t in range(q+1,n):
            u,b = min(m[q],m[t]),max(m[q],m[t])
            if b%u == 0 and b//u <= min(rem[q],rem[t]):
                J.append((t,b//u,u))
        for d in (-1,0,1):
            cap0 = rem[q]-abs(d)
            H[q][q] = d
            for h in range(min(cap0,len(J))+1):
                for L in combinations(J,h):
                    if sum(w for t,w,u in L)>cap0:
                        continue
                    for signs in product((-1,1),repeat=h):
                        tmp = need[q][:]
                        tmp[col[q]] -= sg[q]*d
                        for s,(t,w,u) in zip(signs,L):
                            tmp[col[t]] -= sg[t]*s*m[t]//u
                        if any(tmp):
                            continue
                        ok = True
                        for s,(t,w,u) in zip(signs,L):
                            H[q][t] = s*m[t]//u
                            H[t][q] = s*m[q]//u
                            rem[t] -= w
                            need[t][col[q]] -= sg[q]*H[t][q]
                            if sum(map(abs,need[t]))>rem[t]:
                                ok = False
                        if ok and all(S[t]!=S[t+1] or H[t][:q+1]<=H[t+1][:q+1]
                                      for t in range(q+1,n-1)):
                            if all(psd(B) for B in forms(A,S[:q+1],[r[:q+1] for r in H[:q+1]])):
                                yield from rec(q+1)
                        for t,w,u in L:
                            rem[t] += w
                            need[t][col[q]] += sg[q]*H[t][q]
                            H[t][q] = H[q][t] = 0
    yield from rec(0)


def uniform(A,S):
    """Use the equality vectors already visible on e0 and the three indicators."""
    d = [1,0,0,0]
    M = [[0]*4 for i in range(4)]
    M[0][0] = A-9
    for a,k,i,j,v,m in S:
        t = abs(a) or 3
        d[t] += m
        r = m if a>=0 else -m
        M[0][t] += 3*r*k
        for l,b in enumerate((3*k,9*i,9*j,9*v)):
            M[t][l] += r*b
    plus = [[18*d[i]*(i==j)-g for j,g in enumerate(row)] for i,row in enumerate(M)]
    for u in kernel([row[:3] for row in plus[:3]]):
        if u[0]%9:
            return False
    return True



def plus_X(A,S,H):
    B = forms(A,S,H)[0]
    seq = [0]+[i for i,row in enumerate(S,1) if row[0]]
    return list(kernel([[B[i][j] for j in seq] for i in seq]))


def xdegree(a,k,A):
    assert a
    for d in (24,48,96):
        x=d if (d//3-A*k)%3==0 else -d
        if (x//12-a)%5==0:
            return x
    raise ValueError((a,k,A))

def final_test(A,S,H):
    plus = forms(A,S,H)[0]
    U = list(kernel(plus))
    X = [s for s in S if s[0]]
    V = plus_X(A,S,H)
    for v in U:
        if all(s[0] or not t for t,s in zip(v[1:],S)):
            if (v[0]+sum(xdegree(s[0],s[1],A)*s[-1]*t for s,t in zip(S,v[1:]) if s[0]))%27:
                return 'dimension'
    for v in V:
        if (v[0]+sum(xdegree(s[0],s[1],A)*s[-1]*t for s,t in zip(X,v[1:])))%27:
            return 'dimension'
        if v[0]%9:
            return 'trace'
    if not any(signed_degrees(A,S,U)):
        return 'dimension'
    return 'extend'


def priority(s):
    a,k,i,j,v,m = s
    return (cap(m,k)-abs(i)-abs(j)-abs(v),-k,-m,s)


def refine(A,X,Y,c):
    if not uniform(A,X+Y):
        c['uniform'] += 1
        return
    for chunks in product(*(orbits(r) for r in X+Y)):
        S = tuple(sorted(sum(chunks,()), key=priority))
        c['lists'] += 1
        for H in graphs(A,S):
            c['graphs'] += 1
            status = final_test(A,S,H)
            c[status] += 1
            if status=='extend':
                yield A,S,H



# Supplemental neutral orbits in the principal ternary block.
def signed_degrees(A,S,U):
    """All signed base degrees satisfying the upper endpoint test."""
    choices=[]
    for a,k,i,j,v,m in S:
        if a:
            choices.append((xdegree(a,k,A),))
        else:
            choices.append(tuple(d if d//3%3==A*k%3 else -d
                                 for d in (15,75,375) if d!=15 or m%4==0))
    for choice in product(*choices):
        if all((v[0]+sum(x*q*r[-1] for x,q,r in zip(v[1:],choice,S)))%27==0
               for v in U):
            yield [1,*choice]


def budget(A,S,H):
    w=[1]+[r[-1] for r in S]
    L=forms(A,S,H)[1]
    for i,b in enumerate(w):L[i][i]-=18*b
    R=[[324*v*(i==j)-sum(a*b//u for a,b,u in zip(g,h,w)) for j,h in enumerate(L)] for i,(v,g) in enumerate(zip(w,L))]
    return w,R
def spend(R,m,c):return [[x-m*a*b for x,b in zip(r,c)] for a,r in zip(c,R)]
def candidates(A,S,H,U,d):
    w,R=budget(A,S,H)
    for m in range(1,R[0][0]+1):
        cs=[]
        for i,r in enumerate(R):
            mx=isqrt(r[i]//m)
            step=3*w[i]//gcd(m,w[i]) if i else 1
            cs.append(range(-(mx//step)*step,mx+1,step) if i else [l for l in range(1,mx+1) if l%9])
        for c in product(*cs):
            if any(sum(a*b for a,b in zip(v,c)) for v in U):continue
            if c[0]%3==0 and any(x%9 for x in c):continue
            if c[0]%3 and any((x//3-s[1]*s[-1]*A*c[0])%3 for x,s in zip(c[1:],S)):continue
            if psd(spend(R,m,c)):yield m,c

def families(case):
    A,S,H,U,d=case
    w,R=budget(A,S,H)
    cs=[]
    for m,c in candidates(*case):
        if (c[0]+sum(x for x,y in zip(c[1:],d) if not y))%2:continue
        if (c[0]+sum(x*y for x,y in zip(c[1:],d)))%5:continue
        cs.append((m,c))
    def rec(j,R,F):
        yield F
        for i in range(j,len(cs)):
            m,c=cs[i]; J=spend(R,m,c)
            if psd(J):
                yield from rec(i,J,F+(i,))
    return cs,list(rec(0,R,()))

def sub(x,y,k=1):return [[a-k*b for a,b in zip(r,s)] for r,s in zip(x,y)]
def mul(x,y):return [[sum(a*b for a,b in zip(r,s))for s in zip(*y)]for r in x]

def ext(case,F):
    A,S,H,U,d=case
    w,R=budget(A,S,H)
    L=forms(A,S,H)[1]
    for i,b in enumerate(w):L[i][i]-=9*b
    B=[[a//x for a in r]for x,r in zip(w,L)]
    C=[list(c) for _,c in F] or [[0]*len(w)]
    E=[[m*c[i]//x for m,c in F] or [0] for i,x in enumerate(w)]
    return w,B,C,E

def invsolve(A,b):
    h=[list(map(Fraction,r))+[Fraction(x)] for r,x in zip(A,b)]
    n=len(h[0])-1
    p=[]
    for j in range(n):
        i=len(p)
        k=next((k for k in range(i,len(h)) if h[k][j]),None)
        if k is None:continue
        h[i],h[k]=h[k],h[i]
        h[i]=[x/h[i][j] for x in h[i]]
        for k,r in enumerate(h):
            if k!=i:h[k]=[x-r[j]*y for x,y in zip(r,h[i])]
        p.append(j)
    if any(r[-1] for r in h[len(p):]):return None
    return [h[p.index(j)][-1] if j in p else Fraction(0) for j in range(n)]

def square(v):
    return v>=0 and isqrt(v.numerator)**2==v.numerator and isqrt(v.denominator)**2==v.denominator

def projection(case,F):
    """Check the missing coordinates in the kernel projection of e0."""
    w,B,C,E=ext(case,F)
    r=len(w)
    # R = (243 I + 18 T - T^2) on the base rows
    R=sub(sub(sub([[243*int(i==j) for j in range(r)] for i in range(r)],
                  B,-18),mul(B,B)),mul(E,C))
    v=[row[0] for row in R]
    if not v[0]:
        assert not any(any(row) for row in R)
        return 'inverse'
    z=invsolve(E,[-sum(x*y for x,y in zip(row,v)) for row in B])
    if z is None:
        return 'column'
    basis=list(kernel(E)) if F else []
    assert len(basis)<=1
    def dot(x,y):
        return sum(m*a*b for (m,c),a,b in zip(F,x,y))
    L=243*v[0]-sum(m*x*x for x,m in zip(v,w))-dot(z,z)
    if not basis:
        if L:
            return 'norm'
    else:
        u=basis[0]
        # Completing the square in the one free rational variable
        s=dot(z,u)
        if not square(s*s+dot(u,u)*L):
            return 'square'
    raise ArithmeticError(('Projection not excluded',case,F))


def inverse(case,F):
    """Divisibilities for the first rows of (T-18I)d = 243z."""
    A,S,H,U,d=case
    w,B,C,E=ext(case,F)
    assert F and all(c[0]%3 for c in C)
    Ds=[[r if r%3==A*c[0]%3 else -r for a in range(1,6) for b in range(1,4)
         for r in (2**a*5**b,)] for c in C]
    for actual in signed_degrees(A,S,U):
        left=[sum(a*b for a,b in zip(r,actual))-18*y for r,y in zip(B,actual)]
        mods=[243]+[81*abs(v) for v in actual[1:]]
        # Meet in the middle for the modular equations
        k=len(Ds)//2
        L={tuple((x+sum(a*b for a,b in zip(row,v)))%q
                 for x,q,row in zip(left,mods,E)) for v in product(*Ds[:k])}
        for v in product(*Ds[k:]):
            target=tuple((-sum(a*b for a,b in zip(row[k:],v)))%q
                         for q,row in zip(mods,E))
            if target in L:
                raise ArithmeticError(('Inverse not excluded',case,F))


def main():
    total=Counter()
    for sign in (-1,1):
        c=Counter()
        for A,X,Y in profiles(sign,c):
            for A,S,H in refine(A,X,Y,c):
                U=list(kernel(forms(A,S,H)[0]))
                d=[xdegree(a,k,A) if a else 0 for a,k,*_ in S]
                case=A,S,H,U,d
                cs,sets=families(case)
                print('A, degrees, supplemental types, multisets',
                      A,list(signed_degrees(A,S,U)),len(cs),len(sets))
                for selection in sets:
                    F=[cs[i] for i in selection]
                    verdict=projection(case,F)
                    c[verdict]+=1
                    if verdict=='inverse':
                        inverse(case,F)
        total.update(c)
    print(dict(sorted(total.items())))
    print('No surviving configurations.')


if __name__=='__main__':
    main()
