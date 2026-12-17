"""Exact weight comparisons for eight fours at actual rank 76."""
from fractions import Fraction as F
from itertools import combinations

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

def verify():
    A=F(546876,10**6)
    H0=4*c(20)+2*c(40)
    H=4*c(36)+2*c(56)
    K=H+c(16)+2*c(9)
    L=K+9*c(25)
    first=(7,11,13,17)
    check('budget',A,F(1,10**8)+F(8,16)+67*w-1)
    check('degree triangle',F(1,40),F(1,10000)+F(2,196)+F(2,392))
    check('third odd',4*c(196)+2*c(392)+c(40),K)
    check('mixed at 2 or 3',min(24*c(14),18*c(21)),g(7)+F(13,100))
    check('joint five-seven',24*c(35),g(7)+F(24,100))
    check('at least five large primes',charge((*first,19)),A)
    check('four with nonpacket and five',charge(first)+g(17)-f(17)+5*c(25)+5*c(40),A)
    check('four packets with mixed five',charge(first)+H0+16*c(10),A)
    check('four packets with isolated five',charge(first)+H+5*c(25)+2*c(9),A)
    check('no five, mixed',charge(first)+F(13,100)+H0,A)
    check('no five, isolated',charge(first)+g(17)-f(17)+K,A)
    check('three large, mixed',H0+F(13,100)+5*c(25),L)
    check('three large, joint',H0+F(24,100),L)
    check('three large, M5=5',H0+16*c(10)+6*c(49),L)
    check('three large, M5>5 mixed',min(F(1668,10000),12*c(15)),9*c(25)+2*c(9))
    R=F(312348,10**6)
    check('remaining allowance',R,A-L)
    check('tail',f(7)+f(11)+f(23),R)
    possible=[]
    for P in combinations([7,11,13,17,19],3):
        if charge(P)>=R:
            continue
        p,q,r=P
        possible.append(P)
        if P==(7,11,13):
            check('two replacements',f(p)+g(q)+g(r),R)
        else:
            check(str(P)+' replacement',charge(P)+g(r)-f(r),R)
            check(str(P)+' extra index',charge(P)+f(11),R)
    assert possible==[(7,11,13),(7,11,17),(7,11,19),(7,13,17)]
    print('Remaining triples',possible)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    verify()
