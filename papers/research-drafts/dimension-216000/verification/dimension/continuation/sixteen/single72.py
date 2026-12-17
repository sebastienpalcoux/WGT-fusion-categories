#!/usr/bin/env python3
"""Ternary rank-nine lists at the square of 216000, with a neutral 108."""
from itertools import combinations_with_replacement, product


def two(x):
    return x & -x


def candidates():
    alphabet = {s*2**i*5**j for s,i,j in product((-1,1), range(7), range(4))
                if i+j and (i,j)!=(1,0) and s*2**i*5**j%3 == 1}
    ordered = sorted(alphabet, key=lambda a: (a not in (-8,16),abs(a)))
    for u in sorted(alphabet):
        for v,w in combinations_with_replacement(ordered,2):
            if not {-8,16}.intersection((u,v,w)):
                continue
            c=v+w-u
            if c not in alphabet or 2*(v+w)%u or (u-w)%(3*v) or (u-v)%(3*w):
                continue
            if two(c)==64:
                continue
            a=(u,v,w)
            r=((-u+2*v+2*w)//u,(u-w)//v,(u-v)//w)
            for m in product((0,1),repeat=3):
                marked=[x for x,b in zip(a,m) if b]
                if not {-8,16}.intersection(marked):
                    continue
                if any(b and (not t%2 or (x not in (-8,16) and (x%5 or two(x)>8)))
                       for x,b,t in zip(a,m,r)):
                    continue
                assert set(marked)<={-8,16}
                if m==(1,0,0) and all(two(x)==two(u) for x in (v,w,c)):
                    continue
                yield a,c,r,m


def values(x,b):
    if not b:
        return [0]
    return [-24,-8,8,24] if x==-8 else [-16,16]


def final():
    for a,c,r,m in candidates():
        for col in product(*[values(x,b) for x,b in zip(a,m)]):
            p,q,t=col
            if len({z%5 for z in (-3*p,q,t) if z})!=1:
                continue
            if col<tuple(-x for x in col) or (p-q-t)%two(c):
                continue
            if two(c)==32 and all(b or two(x)>=32 for x,b in zip(a,m)):
                if (p-q-t)%5:
                    continue
            yield a,c,r,col


if __name__=='__main__':
    print('Preliminary masks:',len(list(candidates())))
    for row in final():
        print(*row)
