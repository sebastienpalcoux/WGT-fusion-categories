#!/usr/bin/env python3
"""Compression on one to three triples in the all-even ternary case."""
from itertools import product


def applied(B,x):
    return tuple(sum(i*j for i,j in zip(row,x))%5 for row in B)


def polynomial(B,x,second):
    u=applied(B,x)
    v=applied(B,u)
    w=applied(B,v)
    if second:
        return all((4*c-a)%5==0 for a,c in zip(u,w))
    return all((2*c-b-a)%5==0 for a,b,c in zip(u,v,w))


def lifts(m,r):
    choices=[i for i in range(-64,97,16) if (i-64*r)%5==0]
    return [v for v in product(choices,repeat=m)
            if sum((i-16)**2 for i in v)<2304*m]


def test(second):
    counts=[0,0,0]
    for m,b,k,l in product(range(1,4),(1,2),(-3,-1,1,3),range(1,5)):
        if m*(1216 if abs(k)==1 else 704)>=(1024 if second else 2304):
            continue
        j=3-2*b
        r=(3*l*pow(b,-1,5))%5
        s=(j*(k-l))%5
        a=(r+b*k)%5
        if (a-j*m*k-(1+b)*l)%5:
            continue
        counts[0]+=1
        B=((a,0,-3*m*k),(0,r,0),(-2*k,0,s))
        if not all(polynomial(B,x,second) for x in [(1,2*b,2*j),(1,1,0)]):
            continue
        counts[1]+=1
        for R,S in product(lifts(m,r),lifts(m,s)):
            if any((x-y)%48 for x,y in zip(R,S)):
                continue
            counts[2]+=1
            row=(m,b,k,l,a,r,s,R,S)
            print('lift',row)
            assert row==(2,2,3,3,3,2,0,(48,48),(0,0))
    print("second spectrum" if second else "first spectrum",counts)
    assert counts==([2,0,0] if second else [10,3,1])


def main():
    test(False)
    test(True)
    residues=[]
    for p,lam in ((3,64),(2,-32)):
        g=4*72*(24*p+16)+2*72**2*16*(p+2)**2
        t=1+2*72**2*(p*p+2)
        residues.append((lam*t-g)%25)
    print('vacuum residues modulo 25',residues)
    assert len(set(residues))==2


if __name__=='__main__':
    main()
