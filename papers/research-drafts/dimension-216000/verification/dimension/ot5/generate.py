"""List low orbit lengths, doubled high columns and the auxiliary matrices Y,Z."""
from itertools import product
from columns import dot, classes, low_orbits
from math import isqrt
import sys

def system(s,U):
    t,V=zip(*U)
    c=len(t)
    G=[[dot(u,v,s) for v in V] for u in V]
    Z=[]
    for w in V:
        i=len(Z)
        z=[108*x-y*3 for x,y in zip(w,
             [sum(V[j][k]*t[j]*G[j][i] for j in range(c)) for k in range(len(s))])]
        if any(x%4 for x in z):return
        Z.append(tuple(x//4 for x in z))
    H=[[dot(u,z,s)//3 for z in Z] for u in V]
    assert all(3*H[i][j]==dot(V[i],Z[j],s) for i,j in product(range(c),repeat=2))
    def vectors(i,k,Q,y):
        if k==len(s):
            if not Q and all(dot(u,y,s)==0 for u in V):yield y
            return
        lim=isqrt(Q//s[k])
        d=2 if t[i]%2 or s[k]%2 else 1
        for x in range(-(lim//d)*d,lim+1,d):
            yield from vectors(i,k+1,Q-s[k]*x*x,y+(x,))
    choices=[list(vectors(i,0,H[i][i],())) for i in range(c)]
    def rec(Y):
        i=len(Y)
        if i==c:
            yield Y
            return
        keys=list(zip(s,zip(*V),zip(*Y))) if Y else list(zip(s,zip(*V)))
        for y in choices[i]:
            if any(y[k]>y[l] and keys[k]==keys[l] for k in range(len(s)) for l in range(k+1,len(s))):continue
            if any(dot(v,y,s)!=H[i][j] for j,v in enumerate(Y)):continue
            yield from rec(Y+(y,))
    for Y in rec(()):
        yield [*s,*t,*(x for A in (V,Y,Z) for u in A for x in u)]

def export(mixed):
    count = 0
    with open("systems.in", "w") as f:
        for n in (3, 6, 9):
            for s in low_orbits(n,mixed):
                if len(s) > 6:
                    continue
                for U in classes(s,mixed):
                    assert len(U) <= 6
                    for row in system(s,U):
                        print(len(s), len(U), *row, file=f)
                        count += 1
    print("Systems before choosing F", count)
    assert count == (135 if mixed else 97)

if __name__ == "__main__":
    export(sys.argv[1] == "mixed")
