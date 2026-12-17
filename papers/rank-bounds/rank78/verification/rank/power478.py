"""Additional CRT projections of the sparse final digit."""
from math import prod,lcm
from power477 import project
rows=(
 (7,3,{5:1,13:1},(2,0,4,0)),
 (17,1,{5:1,11:1},(2,1,4,2)),
 (13,1,{7:2,11:1},(12,6,6,3)),
 (11,1,{5:1,7:2,17:1},(22,13,2,1)),
 (17,1,{5:1,7:2,13:1},None),
)
def verify():
    for p,c,J,expected in rows:
        h=lcm(12,p-1,*(q-1 for q in J))
        alive=0
        for d in range(2,2+h//2):
            for i in range(1,c+1):
                W=prod(J)*p**(2*d-1)
                data=[(q,j*W//q) for q,j in J.items()]
                data.append((p*p,i*prod(J)))
                (m,A),(n,B)=project(tuple(data))
                if not A or not B:continue
                assert expected
                a,r,b,s=expected
                assert m%a==n%b==0
                assert all(k%a==r for k in A) and all(k%b==s for k in B)
                alive+=1
        print(p,c,J,expected,'residuals',alive)
        assert bool(alive)==bool(expected)
if __name__=='__main__':verify()
