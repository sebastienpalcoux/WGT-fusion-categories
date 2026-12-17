#!/usr/bin/env python3
"""Degree-20 witness. Exact auxiliary lists, no input. Python 3.9+."""
from itertools import combinations_with_replacement, product

def blocks():
    raw=[2**i*5**j for i in range(6) for j in range(4) if i+j]
    D=[x if x%3==1 else -x for x in raw]
    # Rank nine, five neutral positions
    for u,v,w in product(D,repeat=3):
        if not {4,-8}.intersection((u,v,w)):
            continue
        if 2*(v+w)%u or (u-w)%(3*v) or (u-v)%(3*w):
            continue
        if not all(x%5 for x in (u,v,w)):
            assert u in (4,-8) and u in (v,w)
    print('Rank-nine check passed.')
    # Rank six, three or four neutral positions
    for t,m in product((4,-8),(3,4)):
        L=[x for x in D if not x%5 or x*t>0]
        ans=set()
        for values in combinations_with_replacement(L,m-1):
            a=[t,*values]
            if all(x%5 for x in a):
                continue
            for c in D:
                if sum(a)!=(m-3)*c or any((x-c)%(3*x) for x in a):
                    continue
                b=a[:]
                if m==4:
                    b.remove(c)
                ans.add((tuple(sorted(b)),c))
        print('Signed entry, neutral count, list',t,m,sorted(ans))

def exceptional():
    signs=(-1,1)
    J=[3**a*5**b for a,b in product((1,2,3),repeat=2)]
    count=[0,0,0]
    for r in (-10,50,-250):
        # r includes the sign of the entry of v at its unique even partner
        for y,l,j in product((75,375),J,J):
            D=(y,l,j)
            # In the absence of degree 45 or 135 a singleton 375 is impossible.
            if D.count(375)==1 and not {45,135}.intersection(D):
                continue
            for a,s,p,e1,e2,e3 in product((7,9),signs,signs,signs,signs,signs):
                if (a-16+2160*s+10*p*abs(r)+5*(e1*y+e2*l+e3*j))%512:
                    continue
                count[0]+=1
                for g1,g2,g3 in product(range(-2,3),repeat=3):
                    if not g1:
                        continue
                    cost=g1*g1+g2*g2+g3*g3
                    if cost>7:
                        continue
                    if not any((5+2*r+y*g1+t*g2*l+u*g3*j)%27==0
                               for t in ([0,1] if l in (75,375) else [0])
                               for u in ([0,1] if j in (75,375) else [0])):
                        continue
                    count[1]+=1
                    for h,k in product(range(-1,2),repeat=2):
                        if 2*(h*h+k*k)+cost>7:
                            continue
                        if a-8+4*s*(h+k)+4*p*(1 if r>0 else -1)+e1*g1+e2*g2+e3*g3:
                            continue
                        count[2]+=1
                        assert (5+2*r+y*g1+l*g2+j*g3+36*h+180*k-216*s)%(128*9)
    print('Exceptional-case counts',count)

def partners():
    for e in (0,1):
        k=1-2*e
        candidates=[]
        for b in range(-32,33,2):
            if (b+2)%5==0 and 2*b*b+(1+2*b)**2<=367:
                assert b==-2
        for b,c,s,t in product((1,2,3),(1,2,3),(-1,1),(-1,1)):
            for j in (1,2,3):
                r=s*2*5**b
                y=t*3**c*5**j
                if (k+144*(e-1)+2*r+y)%576==0:
                    candidates.append((r,y))
        print('Self-entry and final partners',e,candidates)

if __name__=='__main__':
    blocks()
    exceptional()
    partners()

