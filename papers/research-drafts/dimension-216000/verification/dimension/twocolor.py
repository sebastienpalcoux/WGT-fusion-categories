"""Restrictions on two residues and their weighted masses at 108000 squared."""
from itertools import combinations_with_replacement, product
from collections import Counter

D = sorted(d if d%3==1 else -d for d in
           (2**i*5**j for i in range(6) for j in range(4) if i+j))
tests = [((0,0),(2,1),None), ((0,3),(2,3),None), ((3,3),(4,3),1),
         ((4,3),(3,3),1), ((3,3),(3,2),2)]
def shapes(f):
    # a = signed neutral degrees, m = orbit sizes, N = neutral square of 3W,
    # z = signed complementary entries. The last pair gives one active row and its signed degree.
    for a in D:
        if 2*f%a or 2*a%f: continue
        yield [f,a],[1,1],[[1,-2],[-2,1]],[(-f-2*a)//3,(-2*f-a)//3],(-f-a,[1,1])
        yield [f,a],[2,2],[[1,-2],[-2,1]],[(-f-2*a)//3,(-2*f-a)//3],(2*(f+a),[-2,-2])
    for m in (3,4):
        N = [[3*(i==j)-1 for j in range(m)] for i in range(m)]
        for tail in combinations_with_replacement(D,m-1):
            a = [f]+list(tail)
            for c in D:
                if sum(a)!=(m-3)*c or any((u-c)%(3*u) for u in a):
                    continue
                yield a,[1]*m,N,[(u-c)//3 for u in a],(c,[-1]*m)
    for u,v,w in product(D,repeat=3):
        if f not in (u,v,w) or v>w: continue
        if (2*(v+w))%u or (u-w)%(3*v) or (u-v)%(3*w): continue
        c = v+w-u
        if c not in D: continue
        N = [[1,2,2],[1,2,-1],[1,-1,2]]
        yield [u,v,w],[1,2,2],N,[(-u+2*v+2*w)//3,(u-w)//3,(u-v)//3],(c,[1,-1,-1])
    for c in D:
        if (f-c)%(3*f): continue
        t = (f-c)//3
        yield [f,f],[1,2],[[1,2],[1,2]],[f-2*t,t],(c,[1,-1])

def dot(row,v):
    return sum(x*y for x,y in zip(row,v))

def scan(f):
    for a,m,N,z,act in shapes(f):
        if any(x%y for x,y in zip(z,a)):
            continue
        for P in product(*[(0,1) if u!=-2 and (u%8 or u==-8) else (0,) for u in a]):
            if not any(b and u==f for b,u in zip(P,a)):
                continue
            x = [b*u for b,u in zip(P,a)]
            g = [dot(row,x) for row in N]
            if any(y%(u&-u) for y,u in zip(g,a)):
                continue
            if act and dot(act[1],x)%(act[0]&-act[0]):
                continue
            if len({(y//(u&-u))%2 for y,u,b in zip(g,a,P) if b})!=1:
                continue
            for U in product(*[(0,1) if u%5 and u!=-32 else (0,) for u in a]):
                if not any(U):
                    continue
                d = [u*b for u,b in zip(a,U)]
                y = [dot(row,d) for row in N]
                if any(v%5 for u,v in zip(a,y) if not u%5):
                    continue
                if act and not act[0]%5 and dot(act[1],d)%5:
                    continue
                for L in (1,2,3,4):
                    code = [(L*b*pow(3*u,-1,5)%5,(3*e//u)*pow(L,-1,5)%5)
                            if u%5 else None for u,b,e in zip(a,y,z)]
                    if any(u==-8 and h and not t and pair[1] not in (2,3)
                           for u,h,t,pair in zip(a,P,U,code)):
                        continue
                    for H,X,r in tests:
                        if any(t and v!=H for t,v in zip(U,code)) or X not in code:
                            continue
                        I = [v==X for v in code]
                        MP = [u*u*k*b for u,k,b in zip(a,m,P)]
                        h = dot(U,MP)//16
                        j = dot(I,MP)//16
                        if not h+j: continue
                        w = [dot(row,[u*b for u,b in zip(a,I)]) for row in N]
                        R = {b*pow(3*u,-1,5)%5 for u,b,t in zip(a,w,U) if t}
                        if len(R)!=1: continue
                        origin = any(u==f and k and b for u,k,b in zip(a,P,I))
                        yield H,X,r,L,R.pop(),h,j,origin,a,P,U,code

if __name__=='__main__':
    report = Counter()
    for f in (4,-8):
        for H,X,r,L,w,h,j,o,a,P,U,code in scan(f):
            assert r is not None and j==r*h and w!=0
            report[H,X,r,L,w,h,j] += 1
    for key,count in sorted(report.items()):
        print(*key,count)

