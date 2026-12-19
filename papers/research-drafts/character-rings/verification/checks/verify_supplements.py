"""Checks for M23, the Tits group, HS and J3. Python 3.11+ standard library.

The few ordinary character degrees and class values are inputs (ATLAS).
These tests cover the finite arithmetic in the proofs. They do not search
for categories, or assume that any hypothetical local data can be realized.
"""
from itertools import combinations_with_replacement as tuples, combinations
from math import isqrt, gcd, lcm, prod


def divisors(n, low=1):
    """Divisors with at least two distinct prime factors."""
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23)
    assert prod(p ** max(i for i in range(25) if n % p**i == 0)
                for p in primes) == n
    small = {i for i in range(1, isqrt(n)+1) if n % i == 0}
    return [d for d in sorted(small | {n//i for i in small})
            if d >= low and sum(d % p == 0 for p in primes) >= 2]


def signed(n, p, r, low):
    return [x for d in divisors(n, low) for x in (d, -d) if x % p == r]


def rep(n, p):
    return (n+p//2) % p - p//2


def splits(n, parts):
    if not n:
        yield ()
    for i, x in enumerate(parts):
        if x <= n:
            for tail in splits(n-x, parts[i:]):
                yield (x,)+tail


def m23():
    assert 927360*11 == 443520*23 == 40320*11*23
    assert 927360*11//2688 == 3795
    assert [x for x in signed(927360, 11, 5, 896) if x%2] == [-2415]
    assert 927360 % 1208
    C = signed(40320, 11, 1, 62)
    assert C == [-120,144,210,-252,320,-384,-560,672,-1440,2520,-6720,8064]
    def t(n):
        return rep(2*abs(n), 23)
    possible = (1,2,3,4,6)
    assert [x for x in C if abs(t(x)) in possible] == [210,-252,320,2520]
    Z = signed(40320, 11, 5, 896)
    assert Z == [896,-1260,-1920,3360,-4032,40320]
    assert [(x, t(x), -2*(x//abs(x))*t(x)) for x in Z if abs(t(x)) in possible] == [
        (896,-2,4), (-1920,-1,-2), (3360,4,-8), (40320,2,-4)]
    involution = {22:6, 45:-3, 230:22, 231:7, 253:13}
    assert not list(splits(210, list(involution)))
    parts = list(splits(320, list(involution)))
    assert sorted(parts) == [(22,22,45,231), (22,45,253), (45,45,230)]
    assert all(sum(involution[i] for i in row)==16 for row in parts)
    assert 3795*16%320 and t(2520)==3
    # For quotients by 23, a prime power or prime can now occur.
    Q = [s*d for d in range(2,40321) if 40320%d==0 for s in (1,-1)
         if s*d%11==1 and (d%9 or d%5==0)]
    assert Q == [-10,12,-21,-32,45,56,-120,210,320,-384,-560,672,-1440,2520,-6720]
    assert 1753*23==40319 and not any(sum(u)==1753 for u in tuples(Q,4))
    assert not (set(map(sum, tuples(Q,2))) & {-746,-812})
    print('M23 arithmetic passed.')


def tits_group():
    P = 2**11*3**3*5**2
    A = signed(P,13,1,26)
    assert [x for x in A if x%16] == [40,-90,300,-675,1080]
    assert not any(x%2 for x in signed(P,13,2,26))
    Z = signed(P,13,6,2048)
    assert not any(z%32 for z in Z)
    assert all(not list(splits(d,[26,27,78])) for d in [40,90])
    assert [x for x in A if x%32==16] == [144,-3600]
    assert not any(x+y-2024 in Z for x,y in tuples(A[2:],2))
    print('Tits arithmetic passed.')

def higman_sims():
    P=4032000
    def seven(x):
        d=abs(x)
        t=rep(d,7)
        return abs(t)<=2 and d>=-825*t
    A=[x for x in signed(P,11,1,175) if seven(x) and (x<0 or x>=1750)]
    assert not any(z%2 for z in signed(P,11,5,896))
    Z=[z for z in signed(P,11,5,896) if seven(z) and (z>0 or z<=-2646)]
    assert A==[-175,-252,-450,-560,-1000,1750,-1792,-2100,2520,-3200,4500,
               -4608,5600,-6720,-7875,8064,-12000,14400,17920,21000,-25200,
               -38400,-56000,67200,-80640,252000,-672000,806400]
    assert Z==[896,1050,2304,-2800,3360,-4032,6000,-8960,-10500,10752,12600,
               -16000,19200,28000,-33600,40320,72000,89600,-126000,336000,
               -403200,4032000]
    rows=[(1+sum(u),u) for u in tuples(A,4) if 1+sum(u) in Z]
    assert rows == [(896,(-175,-450,-1000,2520)),(-4032,(-175,-1000,1750,-4608)),
                    (2304,(-175,1750,-1792,2520)),(896,(-175,1750,2520,-3200)),
                    (896,(1750,2520,4500,-7875))]
    assert [(z,u) for z,u in rows if all(gcd(x,y)>5 or abs(x*y)>P
            for x,y in combinations((z,)+u,2))]==[rows[3]]
    # Character values on 2A, 2B and 5A.
    sizes=(5775,15400,88704)
    chi={1:(1,1,1),175:(15,11,0),896:(0,16,-4),
         1750:(-10,10,0),2520:(24,0,-5),3200:(0,-16,0)}
    assert all(v*n%d==0 for d,R in chi.items() for v,n in zip(R,sizes))
    lam={d:tuple(n*v//d for v,n in zip(R,sizes)) for d,R in chi.items()}
    assert lam=={1:sizes,175:(495,968,0),896:(0,275,-396),
                 1750:(-33,88,0),2520:(55,0,-176),3200:(0,-77,0)}
    assert [{d for d,v in lam.items() if v[i]%p==r}
            for i,(p,r) in enumerate([(2,0),(3,2),(5,0)])]==[
        {896,3200},{175,896},{175,1750,3200}]
    pairs=list(combinations((175,896,3200),2))
    assert {lcm(*pair) for pair in pairs}=={22400}
    assert P*11 == 1980*22400 and [gcd(*pair) for pair in pairs]==[7,25,128]
    def residues(n):
        return range(n-11,-n,-11)
    assert list(residues(7))==[-4]
    assert [y for y in residues(25) if (y-4)%4==0]==[-8]
    assert not [w for w in residues(128) if (w-8)%9==0 and (w-4)%5==0]
    print('HS divisor, projection and matrix arithmetic passed.')


def third_janko():
    D=50232960
    assert D//9720==5168 and 5168 < 85**2 < min(2*5168, D//1920)
    q=D//(17*19)
    def tests(d):
        return rep(2*d,17),rep(2*d,19)
    A=[d for d in divisors(q,86) if max(map(abs,tests(d)))<=4]
    assert A==[135,144,160,162,180,324,486,648,960,1215,1920,2430,2592,2880,
               3240,17280,51840]
    assert [(d,tests(d)) for d in A if d!=135 and not all(v%2 for v in tests(d))]==[
        (324,(2,2)),(648,(4,4)),(1215,(-1,-2)),(1920,(-2,2)),(2430,(-2,-4))]
    assert [m for m in range(3,9,3) if 2*m-1<=8]==[3]
    P=D//19
    C=signed(P,19,1,86)
    assert [x for x in C if x%2]==[153,-1215]
    assert [z for z in signed(P,19,9,86) if z%2 and z%17==0]==[1377]
    Q=[x//17 for x in C if x%17==0 and x!=153]
    assert Q==[-10,-48,-162,180,864,-960,-3240,-15552,17280]
    assert [x for x in Q if x%6]==[-10]
    for row,count,total in [((324,1215,1215),2,-134),((324,324),3,-296),((2430,),1,28)]:
        eta=[tests(x)[1]//2 for x in row]
        assert 3+sum(e*e for e in eta)+count==8
        assert 1377-1-3*1920-sum(e*x for x,e in zip(row,eta))==17*total
        assert not any(sum(u)==total for u in tuples(Q,count))
    print('J3 intersection and signed sums passed.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so that assertions are active.')
    m23()
    tits_group()
    higman_sims()
    third_janko()

