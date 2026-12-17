"""Exact checks for four fours, a single seven-packet and dyadically mixed five."""
from itertools import product
from math import gcd
from collections import Counter
from fractions import Fraction as F
from smallten74 import c, w, checks
import pairgrid76 as pg


def preliminary_costs():
    # Signs at seven. Omissions of 2, 3, 5 and the extra paired copy.
    possible = [7*z for z in range(2,91) if z%7 in (1,6)
             and any(z == 2**i*3**j*5**k
                                      for i,j,k in product(range(7),range(5),range(3)))]
    assert possible[:2] == [42,56]
    for power, bound in ((4,56),(9,189),(25,350)):
        assert min(z for z in possible if z%power==0)==bound
    assert [z for z in possible if z%12==6]==[42,630]
    assert F(2,42)>F(2,56)+F(1,189)+F(1,350)+F(1,6300)
    for x in (0,1):
        R=F(4,16)+F(1,7)+64*w+F(1,6300**2)-1
        R-=(3-x)*c(42)+c(56)+c(189)+c(350)+x*c(630)+2*x*c(6)
        R-=c(36)+c(100)+x*c(150)
        print('Active five upper bound', x, R)
        assert R<F(279,1000)
    # Per primitive phase with 3 as a neighbor, excluding N=6 with a ten.
    goal=F(279,4000)
    assert min(4*c(20)+2*c(15), 4*(c(10)+c(30)),
               2*(c(10)+c(30))+3*c(15))>goal
    # Per primitive phase at gamma=2 when 2 is the only neighbor.
    assert 2*(c(10)+c(50)+c(25))==goal
    assert min(5*c(25),4*c(40)+c(25),3*c(20)+c(100)+c(50),
               6*c(20),4*(c(10)+c(50)),2*(c(10)+c(50))+3*c(20))>goal
    assert 5**60>(8*3**11)**6


def projected(r,p,e):
    # The two types U (3-free) and V (5-free) cannot meet in P_p.
    j=2 if p==3 else 3
    n=p**e
    for mask in product((0,1),repeat=6):
        if any((t[j]==0 and not z) or (t[j]==e and z) for t,z in zip(r,mask)):
            continue
        if (any(z and t[2]==0 for t,z in zip(r,mask))
            and any(z and t[3]==0 for t,z in zip(r,mask))):
            continue
        if sum(z*pg.val(t,n) for t,z in zip(r,mask))%n==1:
            yield mask


def moments(D, r, T, Q, i):
    assert D.count(D[i])==1
    Xi=abs(D[i])
    ranges=[]
    for j,y in enumerate(D):
        g=gcd(Xi,y)
        J=7
        for k,p,A in ((2,3,T),(3,5,Q)):
            if (A[i] and r[i][k]>=r[j][k]) or (A[j] and r[j][k]>=r[i][k]):
                J*=p
        ranges.append([Xi//g*(J//7)*h for h in range(1,(2*g-1)//J+1)])
    return [v for v in product(*ranges)
            if sum(d*z for d,z in zip(D,v))==0
            and sum(d*z*z for d,z in zip(D,v))==0]


def grid():
    # Continue the final twelve rows from the verified earlier sieve.
    n=36
    rows=pg.filterrows(pg.first(3,n),3,n)
    for m in [72,360,1080,3240]+[3240*3**i for i in range(1,9)]:
        rows=pg.filterrows(pg.lift(rows,n,m),3,m)
        n=m
    assert len(rows)==12 and n>60
    assert all(t[2]<pg.levels(n)[1] for row in rows for t in row)
    total=Counter()
    for row in sorted(rows):
        r=(row[0],*row)
        for b in range(max(2,max(t[2] for t in r)),12):
            for g in range(max(1,max(t[3] for t in r)),60):
                if (8*3**b*5**g)%7 not in (1,6):
                    continue
                M=8*3**b*5**g*7
                D=tuple(s*2**a*3**u*5**v for s,a,u,v in r)
                if sum(D)!=1:continue
                for T,Q in product(projected(r,3,b),projected(r,5,g)):
                    total[b,g]+=1
                    print('Grid survivor', b,g,D,T,Q)
                    if b==3:
                        assert abs(D[2])==225 and abs(D[5])==216
                        assert Q[2] and r[2][3]>=r[5][3]
                        assert D.count(D[2])==1 and 2*gcd(D[2],D[5])<35
                    elif D[-1]==1000:
                        assert 1000**2<M
                        assert not moments(D,r,T,Q,5)
                    else:
                        assert D[3:5]==(1000,216) and 1000**2<M
                        L=moments(D,r,T,Q,3)
                        R=moments(D,r,T,Q,4)
                        assert (len(L),len(R))==(3,2)
                        A=[(u,v) for u,v in product(L,R) if u[4]*216==v[3]*1000]
                        assert len(A)==3
                        q=sorted(sum(d*x*y for d,x,y in zip(D,u,v)) for u,v in A)
                        assert q==[-1377000,-405000,-405000]
    assert total==Counter({(3,3):2,(6,3):3})


def active_blocks():
    # x=0 by the strengthened pair grid. Count before all five-active labels.
    R=F(4,16)+F(1,7)+64*w+F(1,31500**2)-1
    R-=3*c(42)+c(56)+c(63)+c(875)+c(36)+c(500)

    cases=[('four-label phase',[40]*16,0,0),
           ('all phases longer',[20]*20,0,0),
           ('second blocks',[10,50]*12,0,0),
           ('at least six extras',[10,50]*8+[20]*6,0,0)]
    assert 18*c(20)+4*(c(10)+c(50))>F(279,1000)
    for name,charges,overlap,extra in checks(0):
        if name not in ('no tens','four extra'):
            cases.append(('four extras',[10,50]*8+[25]*4+charges,overlap,extra))
    margins={}
    for name,charges,overlap,extra in cases:
        for s in range(29):
            room=56-2*s-2*(s%2)-len(charges)
            if room<0:continue
            spent=s*(c(6)+c(18))+2*(s%2)*c(18)+sum(map(c,charges))+extra
            need=max(0,(s+3)//4-overlap)
            for a in range(1+(need>0)):
                m=max(1,need-1) if a else need
                if room<m:continue
                total=spent+(m-a)*c(12)+a*c(750)+max(0,room-m-3)*c(9)
                margins[name]=min(margins.get(name,1),total-R)
    assert len(margins)==5
    for name,g in sorted(margins.items()):
        print('Block margin', name, g)
        assert g>F(13,1000)


def final_exponents():
    assert 76<9**2 and 8**5<3**10 and 5**5<3**8
    for a,eps in product((2,3),(-1,1)):
        h=0
        for i in range(1,50):
            d=1 if i==1 else 4*5**(i-2)
            test=[h+k*d for k in range(4 if i==1 else 5)
                  if (7*2**(a-1)*pow(3,h+k*d,5**i)+eps)%5**i==0]
            assert len(test)==1
            h=test[0]
        print('Least beta at modulus 5^49', a,eps,h)
        assert h>2**77
        for g in range(3,50,2):
            for b in range(2,10+8*g):
                if 7*3**b>=2**(5*a)*5**(5*g):continue
                if (7*2**(a-1)*3**b+eps)%5**(g-1):continue
                assert (2**a*3**b*5**g+eps)%7


def verify():
    preliminary_costs()
    grid()
    active_blocks()
    final_exponents()
    print('Mixed five with four fours and one seven-packet excluded.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    verify()
