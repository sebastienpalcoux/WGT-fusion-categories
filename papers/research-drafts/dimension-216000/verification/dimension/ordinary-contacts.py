#!/usr/bin/env python3
"""The two even contacts for a neutral 108 at ordinary 108000 squared."""
from itertools import product,combinations_with_replacement
from collections import Counter
def contacts(n):
    for h,l,j in product((1,2),(0,1),(1,2,3)):
        b=2**h*3**l
        d=b*5**j
        for t in range(1-n*b,n*b):
            if (t-n*b)%3:continue
            for s in (-1,1):yield s*n*d,s*5**j*t,d,n,s,t
def groups():
    for a in contacts(2):yield (a,)
    yield from combinations_with_replacement(contacts(1),2)
def run():
    odd=[s*3**a*5**b for s,a,b in product((-1,1),(1,2,3),(1,2,3))
         if (a,b)!=(3,3)]
    count=Counter()
    for g in groups():
        R=sum(t[0]for t in g)
        Y=abs(5+2*sum(t[1]for t in g))
        if Y not in (75,375):continue
        count['traces']+=1
        for m,sg in product((2,3),(-1,1)):
            w=5+2*R+sg*m*Y
            for L in (odd if m==2 else [0]):
                choices={0,L}if abs(L)in(75,375)else {0}
                for t in choices:
                    if (w+t)%27:continue
                    count['degree']+=1
                    for f in (-1,1):
                        if (w+L-216*f)%3456:continue
                        print('survivor',g,Y,m,sg,L,t,f)
                        count['remaining']+=1
    print(count)
    if count['remaining']:raise RuntimeError('Unresolved configurations')
if __name__=='__main__':run()
