"""Exact savings in the eight-fours argument at rank at most 78."""
from fractions import Fraction as F
from itertools import combinations

w=F(1,64)
def c(b):
    return w-F(1,b*b)
def f(p):
    return p*w-F(1,p)
def g(p):
    return p*c(p*p)
def margin(name,x,y):
    assert x>y,(name,x,y)
    print(name,x-y)

def verify():
    A=F(578126,10**6)
    H0=4*c(20)+2*c(40)
    H=4*c(36)+2*c(56)
    K=H+c(16)+2*c(9)
    L=K+9*c(25)
    Q=(7,11,13,17)
    G=sum(map(f,Q))
    margin('allowance',A,F(1,10**8)+F(8,16)+69*w-1)
    margin('third prime',70+8+2,78)
    margin('pair',55+8+2+6+12,78)
    margin('positive extra index',f(11),w)
    margin('fifth prime',G+f(19),A)
    margin('four, no five, mixed',G+F(13,100)+H0,A)
    margin('four, no five, isolated',G+g(17)-f(17)+5*c(49)+K,A)
    margin('four, five, nonpacket',G+g(17)-f(17)+5*c(25)+5*c(40),A)
    margin('four, five, packets',G+sum(c(2*p) for p in Q)+H0+5*c(25),A)
    J=L+3*c(14)
    margin('three, mixed',H0+F(13,100)+5*c(25),J)
    margin('three, joint',H0+F(24,100),J)
    margin('three, five mixed, higher',min(F(1668,10000),12*c(15)),9*c(25)+2*c(9))
    margin('three, five mixed, minimal',H0+16*c(10)+6*c(49),L)
    R=F(312030,10**6)
    margin('net allowance',R,A-J)
    margin('tail',f(7)+f(11)+f(23),R)
    alive=[]
    for T in combinations((7,11,13,17,19),3):
        F0=sum(map(f,T))
        if F0>=R:continue
        alive.append(T)
        p,q,r=T
        if T==(7,11,13):
            margin('two replacements',f(p)+g(q)+g(r),R)
        else:
            margin('replacement '+str(T),F0+g(r)-f(r),R)
            margin('extra index '+str(T),F0+f(11)-c(14),R)
    assert alive==[(7,11,13),(7,11,17),(7,11,19),(7,13,17)]
    print('remaining triples',alive)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required.')
    verify()
