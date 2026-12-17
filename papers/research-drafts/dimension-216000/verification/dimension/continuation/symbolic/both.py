"""Ternary column test for the extra prime."""
from math import gcd,isqrt,lcm
from itertools import product
from collections import Counter



DEGREES = sorted(
    ((x*y*z, min(x*min(y,5), x*z, y*z))
     for x, y, z in product((1, 2, 4, 8, 16), (1, 5, 25), (1, 7, 49))),
    reverse=True,
)



def orbits(p,degrees=DEGREES):
    opts=set()
    for d,g in degrees:
        for n in range(1,13):
            if (p-1)%n or p>1+g*n:continue
            for m in range(n,36,n):
                for k in (1,2,-1,-2):
                    if m*k*k+1<=36 and (k-d)%3==0:
                        opts.add((m,d,k))
    opts=sorted(opts)
    def rec(x,start,room):
        if x:yield x
        for j in range(start,len(opts)):
            m,d,k=opts[j]
            cost=m*k*k
            if cost>room:continue
            yield from rec(x+[opts[j]],j,room-cost)
    return rec([],0,34)


def psd(M):
    M=[list(row) for row in M]
    while M:
        a=M[0][0]
        if a<0 or (a==0 and any(M[0])):return False
        if a:
            M=[[a*x-u*v for x,v in zip(r[1:],M[0][1:])] for r in M[1:] for u in [r[0]]]
        else:M=[r[1:] for r in M[1:]]
    return True



def restricted(p,I,a):
    levels=[(1,1,a)]+I
    m,d,k=map(tuple,zip(*levels))
    lam=(a+sum(b*j*f for b,f,j in I))%p
    n=len(m)
    U=[[] for r in m]
    U[0]=[tuple(x*b for x,b in zip(k,m))]
    # Each row has weighted squared norm at most 36.
    L=lcm(*m)
    for i in range(1,n):
        def rec(v,j,room,Z):
            if j==n:
                if (Z-lam*d[i])%p==0:
                    yield tuple(v)
                return
            limit=isqrt(room*m[j]//L)
            step=m[j]//gcd(m[i],m[j])
            for x in range(-(limit//step)*step,limit+1,step):
                if (x-m[j]*d[i]*d[j])%3:continue
                if x and m[i]*x*x>36*m[j]:continue
                yield from rec(v+[x],j+1,room-L//m[j]*x*x,Z+d[j]*x)
        U[i]=list(rec([k[i]],1,36*L//m[i]-k[i]**2*L,k[i]))
        if not U[i]:return
    def combine(T,i):
        if i==n:
            if psd([[36*L//m[j]*(j==h)-sum(r*s*(L//b) for r,s,b in zip(u,v,m))
                 for h,v in enumerate(T)] for j,u in enumerate(T)]):
                yield T
            return
        for row in U[i]:
            if all(m[i]*row[j]==m[j]*r[i] for j,r in enumerate(T)):
                yield from combine(T+[row],i+1)
    yield from combine([],0)

def prime(p):return p>1 and all(p%j for j in range(2,isqrt(p)+1))

def test(lo,hi):
    cnt=Counter()
    for p in range(lo,hi+1):
        if not prime(p):continue
        cnt['primes']+=1
        for I in orbits(p):
            cnt['orbits']+=1
            w=1
            room=36-sum(m*k*k for m,d,k in I)
            for a in (1,-2,4,-5):
                if a*a+w>room:continue
                cnt['A']+=1
                for T in restricted(p,I,a):
                    cnt['restricted']+=1
                    assert p==491 and I==[(7,2800,1)]
                    assert not any((k+2800*b)%p==0
                         for k in range(1,6) for b in range(-15,16))
    print("Mixed or lower at five",dict(cnt))


def profiles(p, a):
    """Low p-inertia orbits. Each item is (degree, size, G_ii, G_i0)."""
    options = []
    for x, y, z in product((1, 2, 4, 8, 16), (1, 3, 9), (1, 7, 49)):
        d, g = x*y*z, min(x*y, x*z, y*z)
        for n in range(2, 30):
            if (p-1) % n or n*g < p-1:
                continue
            for u in range(1, 30//n+1):
                if (u-a*d*d) % 5 or n*u >= 30:
                    continue
                limit = isqrt(min(30*u-n*u*u, a*(30-a)//n))
                for k in range(-limit, limit+1):
                    if a*u < k*k or (a*u == k*k and (a*d-k)%25):
                        continue
                    if (k-a*d) % 5 == 0:
                        options.append((d, n, u, k))

    def rec(rows, start, room):
        yield rows
        for j in range(start, len(options)):
            d, n, u, k = options[j]
            if n*k*k > room:
                continue
            more = rows+[options[j]]
            M = sum(s for e, s, v, h in more)
            if all(h*h+M+s*(v*v-1) <= 30*v for e, s, v, h in more):
                yield from rec(more, j, room-n*k*k)

    yield from rec([], 0, a*(30-a))


def compatible(a, I, p):
    if not I:
        raise AssertionError

    for i, (d, n, u, k) in enumerate(I):
        if 30*u < k*k+n*u*u:
            return False
        rows = {(k+n*u*d, 30*u-k*k-n*u*u)}
        others = [(e, m) for e, m, b, l in I[:i]+I[i+1:]]

        for e, m in others:
            nxt = set()
            for residue, room in rows:
                limit = isqrt(room//m)
                for y in range(-limit, limit+1):
                    if (y-a*d*e) % 5 or y == 0:
                        continue
                    nxt.add((residue+m*y*e, room-m*y*y))
            rows = nxt
        if not any(residue % p == 0 for residue, room in rows):
            return False
    return True



def disjoint(lo,hi):
    counts=Counter()
    for p in range(lo,hi+1):
        if not prime(p):continue
        for a in range(1,30):
            if a%5==0:continue
            for I in profiles(p,a):
                if not I:continue
                counts['profiles']+=1
                if (a+sum(n*d*k for d,n,u,k in I))%p:continue
                counts['vacuum']+=1
                assert not compatible(a,I,p), (p,a,I)
    print('Disjoint at five',dict(counts))


def no_three(lo,hi):
    counts=Counter()
    for p in range(lo,hi+1):
        if not prime(p):continue
        if p==467:
            assert not any((p-1)%n==0 and n*16>=p-1 for n in range(1,68))
            continue
        for n in range(30,56):
            if (p-1)%n or n*16<p-1:continue
            counts['choices']+=1
            for k in range(-6,7):
                if k*k+n<=56:
                    assert (k+n*400)%p, (p,n,k)
    print('Without three',dict(counts))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    no_three(464,961)
    test(464,961)
    disjoint(464,961)
    print("No remaining primes.")

