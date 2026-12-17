"""Signed orbit sums for the 72-columns of the positive quotient at dyadic valuation ten."""
from itertools import product


def verify():
    odd=[s*3**a*5**b for a,b,s in product((1,2),(1,2,3),(-1,1))]
    partner=[s*2**a*5**b for a,b,s in product((1,2,3),(1,2,3),(-1,1))]
    large=[(j,r) for j,r in product(odd,partner)
           if (143+j+2*r)%1152==0]
    contacts=[]
    for j,r,c in product(odd,partner,(-1800,-360,360,1800)):
        t=143+j+2*r+2*c
        if r%125 and t%1152==0:
            contacts.append((j,r,c,t//1152))
    print('Large orbits',large)
    print('Paired contacts',contacts)
    assert not large and contacts==[(-375,-100,-360,-1)]


if __name__=='__main__':
    verify()
