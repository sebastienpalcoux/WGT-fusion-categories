"""Signed parameter and membership test for the ordinary odd-active branch."""
from itertools import product, combinations_with_replacement

D = sorted((-2)**i * (-5)**j for i in range(7) for j in range(4)
           if i+j and (i,j)!=(1,0))


def lowbit(x):
    return x & -x


def shapes(a):
    """Shape, signed neutral degrees / 9, rho, neutral 3W, active row, mark."""
    yield '1', [a], [-3], [[-1]], [-1], 0

    for b in (a, -2*a, -a//2):
        c = -a-b
        if b in D and c in D and lowbit(c) <= lowbit(a):
            yield ('2', [a,b], [-1-2*b//a, -1-2*a//b],
                   [[1,-2],[-2,1]], [1,1], 0)

    for c in D:
        if c%a or lowbit(c)>lowbit(a):
            continue
        for mark in (0,1):
            yield ('W', [a,a], [1+2*c//a,1-c//a],
                   [[1,2],[1,2]], [1,-1], mark)
        for m in (3,4):
            M = [[3*(i==j)-1 for j in range(m)] for i in range(m)]
            for others in combinations_with_replacement([b for b in D if not c%b],m-1):
                x = [a,*others]
                if sum(x)==(m-3)*c:
                    yield '6', x, [1-c//b for b in x], M, [-1]*m, 0

    for f,b,h in product(D,repeat=3):
        if b>h or a not in (f,b,h) or 2*(b+h)%f or (f-h)%(3*b) or (f-b)%(3*h):
            continue
        c = b+h-f
        if c not in D or lowbit(c)>lowbit(a):
            continue
        for mark,x in enumerate([f,b,h]):
            if x==a:
                yield ('9', [f,b,h], [1+2*c//f,1-c//b,1-c//h],
                       [[1,2,2],[1,2,-1],[1,-1,2]], [1,-1,-1], mark)


def masked(a,r0):
    for shape,x,r,M,L,i in shapes(a):
        for mask in product(*[(0,1) if b%5 and t%5==r0 else (0,)
                              for b,t in zip(x,r)]):
            W = [sum(z*b*k for z,b,k in zip(row,x,mask)) for row in M]
            if any((k or b%5==0) and (r0*w-3*b)%5
                   for b,k,w in zip(x,mask,W)):
                continue
            yield shape,x,r,i,mask,W


for a in (4,-8):
    exception = set()
    for r0 in range(1,5):
        for shape,x,r,i,b,W in masked(a,r0):
            if not b[i] and W[i]%5:
                exception.add((r0,r[i]%2,r[i]%5,W[i]*pow(3*a,-1,5)%5))
    print(a, sorted(exception))
    assert exception=={(3,0,0,2)}

even = set()
for shape,x,r,M,L,i in shapes(4):
    if not r[i]%2:
        even.add((shape,i))
        assert all(t%8==4 for t in x)
print('even',sorted(even))
assert even=={('9',1),('9',2),('W',1)}
