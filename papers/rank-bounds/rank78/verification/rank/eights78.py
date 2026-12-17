"""Weight inequalities and 7,11 with large 17 at eight fours, rank 77."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import gcd, prod
from rectpair import rows

w=F(1,64)
def c(b):
    return w-F(1,b*b)
def f(p):
    return p*w-F(1,p)
def g(p):
    return p*c(p*p)
def charge(P):
    return sum(map(f,P))
def check(name,a,b):
    assert a>b,(name,a,b)
    print(name,'margin',a-b)

def weights():
    A=F(562501,10**6)
    H0=4*c(20)+2*c(40)
    H=4*c(36)+2*c(56)
    K=H+c(16)+2*c(9)
    L=K+9*c(25)
    first=(7,11,13,17)
    check('budget',A,F(1,10**8)+F(8,16)+68*w-1)
    check('degree triangle',F(1,40),F(1,10000)+F(2,196)+F(2,392))
    check('third odd',4*c(196)+2*c(392)+c(40),K)
    check('mixed at 2 or 3',min(24*c(14),18*c(21)),g(7)+F(13,100))
    check('joint five-seven',24*c(35),g(7)+F(24,100))
    check('at least five large primes',charge((*first,19)),A)
    check('four with nonpacket and five',charge(first)+g(17)-f(17)+5*c(25)+5*c(40),A)
    check('full odd, mixed',F(1,16),F(1,10000)+F(1,20)+F(1,1260))
    check('full odd, isolated',F(1,32),F(1,10000)+F(1,36)+F(1,2772))
    check('isolated improvement',2*c(36)+2*c(2772)+2*c(56)+c(40),H+c(56))
    check('four packets with mixed five',charge(first)+H0+c(16)+16*c(10),A)
    check('four packets with isolated five',charge(first)+H+c(56)+5*c(25)+2*c(9),A)
    check('no five, mixed',charge(first)+F(13,100)+H0,A)
    check('no five, isolated',charge(first)+g(17)-f(17)+K+5*c(49),A)
    check('three large, mixed',H0+F(13,100)+5*c(25),L)
    check('three large, joint',H0+F(24,100),L)
    check('three large, M5=5',H0+16*c(10)+6*c(49),L)
    check('three large, M5>5 mixed',min(F(1668,10000),12*c(15)),9*c(25)+2*c(9))
    R=F(327973,10**6)
    check('remaining allowance',R,A-L)
    check('tail',f(7)+f(11)+f(23),R)
    possible=[]
    for T in combinations([7,11,13,17,19],3):
        if charge(T)>=R:
            continue
        p,q,r=T
        possible.append(T)
        if T==(7,11,13):
            check('two replacements',f(p)+g(q)+g(r),R)
        else:
            u=q if T==(7,11,17) else r
            check(str(T)+' replacement at '+str(u),charge(T)+g(u)-f(u),R)
            check(str(T)+' extra index',charge(T)+f(11),R)
    assert possible==[(7,11,13),(7,11,17),(7,11,19),(7,13,17)]
    print('Remaining triples',possible)
    check('17 mixed or at least 32 active',
          f(7)+f(11)+g(17)+min(F(13,100),15*c(289))+H0+5*c(25),A)

P=(3,5,7,11,17)
J=(7,11)
W=prod(P)
N=240
L=16*9*25*17*gcd(*(x**N-1 for x in (2,3,5,17)))

def required(V):
    # One odd degree forces the entire common divisor to be odd.
    for i in range(3):
        x=V[i]
        for y in V[i+1:]:
            h=gcd(x,y,W)
            if h==7 and x%11 and y%11:
                return False
            if 77%h==0 and x%17 and y%17:
                return False
    return True

@cache
def group(m,even):
    # Multiplicative subgroup modulo W/m.
    n=W//m
    H={1%n}
    for b in (2,3,5,17):
        if (b==2 and even) or m%b==0:
            for x in H.copy():
                y=x*b%n
                while y not in H:
                    H.add(y)
                    y=y*b%n
    return H

def allowed(x,even,s):
    m=gcd(x,W)
    return (s*x//m)%(W//m) in group(m,even)

@cache
def parts(m):
    # Odd part before sign, with exactly the primes of m.
    d={gcd(m,77)}
    for b,a in ((3,2),(5,2),(17,1)):
        if m%b==0:
            B={pow(b,j,L) for j in range(1,N+a)}
            d={x*y%L for x in d for y in B}
    return d

@cache
def values(x,high):
    m=gcd(x,W)
    v=W//m
    by=defaultdict(list)
    for i in range(4 if high else 1,N+4):
        z=pow(2,i,L)
        for s in (-1,1):
            by[s*z%v].append(s*z%L)
    # Solve (d/m) * z = x/m modulo W/m.
    return {d*z%L for d in parts(m) for z in by[(x//m)*pow(d//m,-1,v)%v]}

def hit(V,target,a,b):
    def high(x):
        return bool(x%17 and any(u%17 and gcd(x,u,W)==1 for u in V[3:]))
    x,y=values(a,high(a)),values(b,high(b))
    if len(x)>len(y):
        x,y=y,x
    return any((target-u)%L in y for u in x)

def lift():
    assert L==1144663745425200 and L%W==0
    for x,a in ((2,4),(3,2),(5,2),(17,1)):
        assert (x**(a+N)-x**a)%L==0
    c=Counter()
    for V in rows(P,J):
        c['all']+=1
        if not required(V):
            continue
        c['support']+=1
        if not any(all(allowed(x,False,s) for x in V[:3]) for s in (-1,1)):
            continue
        c['odd']+=1
        if not all(any(allowed(x,True,s) for s in (-1,1)) for x in V[3:]):
            continue
        c['even']+=1
        i=next(i for i,x in enumerate(V[:3]) if gcd(x,W)==1309)
        j,k=(i+1)%3,(i+2)%3
        for x in {s*d%L for d in parts(1309) for s in (-1,1) if s*d%W==V[i]}:
            assert not (hit(V,-1-x,V[3],V[i+4]) and hit(V,-1+x,V[j+4],V[k+4])),(V,x)
    assert c==Counter(all=1260,support=204,odd=106,even=66)
    print('Eight fours',P,J,c,'survivors 0')
    parts.cache_clear()
    values.cache_clear()

def verify():
    weights()
    lift()

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    verify()
