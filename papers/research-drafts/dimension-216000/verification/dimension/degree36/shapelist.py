"""Dyadic shapes for the ternary and larger-prime computations.
Run this module to emit shapes.dat to stdout. Degrees are divided
by four, signs are used on each block, and active rows need only
be listed once up to sign. The detailed shape list is in the text.
"""
from itertools import combinations, combinations_with_replacement
from rank8 import D
ds=[a for a in D if a>0]
def blocks(only_types=True):
    types=(5,25,7,49) if only_types else tuple(ds)
    def test(*a):
        return any(abs(x) in types for x in a)
    for x in types:
        yield 1,[4*x],[[4]],[]
        yield 2,[2*x],[[-2]],[(2*x,[2])]
        if 11025%(3*x)==0:yield 3,[2*x]*3,[[4*(i==j)-2 for j in range(3)]for i in range(3)],[(6*x,[2]*3)]
        for y in ds:
            if y%x:continue
            u=[1,-1,1]
            yield 4,[2*x,2*x,2*y],[[4*(i==j)-2*u[i]*u[j]for i in range(3)]for j in range(3)],[(2*y,[2,-2,2])]
            yield 5,[2*x]*2,[[2]*2]*2,[(2*y,[2,-2])]
        yield 6,[x,x],[[-1]*2]*2,[(x,[1,1])]
        yield 7,[-x,x],[[1,3],[3,1]],[(x,[1,-1])]
        if 11025%(3*x)==0:yield 7,[x,3*x],[[1,3],[3,1]],[(x,[1,-1])]
        yield 8,[x]*4,[[1]*4]*4,[]
        for h in [3,5]:
            if 11025%(h*x)==0:
                yield 9,[2*x,-h*x,(4-h)*x],[[0,2,2],[2,3,-1],[2,-1,3]],[(h*x,[2,-1,-1])]
    for t in ds:
      if not any(t%x==0 for x in types): continue
      for f in [4,6]:
        opts=[a for a in D if t%a==0 and (t//a+1)%4==0]
        def rec(a,b,i0):
            if len(a)==f:
                if not b and test(*a):yield a
                return
            for i in range(i0,len(opts)):
                if opts[i]*(f-len(a))>b:break
                if opts[-1]*(f-len(a))<b:break
                yield from rec(a+[opts[i]],b-opts[i],i)
        for a in rec([],(4-f)*t,0):
            yield 10+f,a,[[4*(i==j)-1 for i in range(f)]for j in range(f)],[(t,[1]*f)]
      opts=[a for a in D if t%a==0]
      for triple in combinations_with_replacement(opts,3):
        if sum(triple)!=-t or not test(*triple):continue
        a=[x for x in triple for _ in (0,1)]
        yield 17,a,[[2*(i//2==j//2)-1 for i in range(6)]for j in range(6)],[(t,[1]*6)]
      neg=[]
      if t%3==0 and t>3:neg.append([t]*3+[t//3]*3)
      neg.extend([t]*4+[a,-a]for a in opts if a>0)
      for a in neg:
        if not test(*a):continue
        ac=[]
        for pos in combinations(range(1,6),2):
            row=[1]+[2*(j in pos)-1 for j in range(1,6)]
            d=sum(s*(t-x)//2 for s,x in zip(row,a))
            assert abs(d)>1 and 11025%d==0
            ac.append((d,row))
        yield 18,a,[[1-2*(i==j) for i in range(6)]for j in range(6)],ac

def large():
    pairs=list(combinations(range(1,6),2))
    D=[[1 if j==0 or j in p else -1 for p in pairs] for j in range(6)]
    B10=[[4*(i==j)-sum(a[i]*a[j]for a in D)//2 for i in range(10)]
         for j in range(10)] + D
    B8=[[1,1,1,1,1,1,1,1],  [1,1,1,1,-1,-1,-1,-1],
        [1,1,1,1,-1,-1,1,1],[1,1,1,1,1,1,-1,-1],
        [1,-1,-1,1,1,1,0,0],[1,-1,-1,1,1,1,0,0],
        [1,-1,1,-1,0,0,1,1],[1,-1,1,-1,0,0,1,1],
        [1,-1,-1,1,-1,-1,0,0],[1,-1,1,-1,0,0,-1,-1],
        [1,1,-1,-1,0,0,0,0]]
    for line in open('rout1'):
        n,*r=map(int,line.split())
        yield 20+n,n,r,B10 if n==10 else B8

def records(only_types=True):
    for kind,r,B,act in blocks(only_types):
        yield kind,len(r),r+[t for t,_ in act],B+[row for _,row in act]
    yield from large()

if __name__=='__main__':
    from collections import Counter
    from sys import stderr
    c=Counter()
    for kind,r,B,act in blocks():
        c[kind]+=1
        print(kind,len(r),len(act),*r,*(d for d,_ in act),*(y for b in B for y in b),*(y for _,b in act for y in b))
    print(c,file=stderr)

