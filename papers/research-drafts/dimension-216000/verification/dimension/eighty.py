"""Ternary blocks attached to the mixed dyadic block at 80."""
from itertools import combinations_with_replacement, product

D = [2**i * 5**j for i in range(6) for j in range(4) if i+j]
D = sorted(d if d%3 == 1 else -d for d in D)
X = (4,1)
Z = {(3,4), (2,2)}

def shapes():
    # Signed neutral degrees, neutral orbit sums of 3W,
    # a signed active degree and its row sums, ratios Wd/d.
    for a in D:
        if 8%a or 2*a%4:
            continue
        z = [(-4-2*a)//3, (-8-a)//3]
        if z[0]%4 or z[1]%a:
            continue
        # Neutral data suffice, so omit active checks here.
        yield [4,a], [[1,-2],[-2,1]], None, [], [3*z[0]//4,3*z[1]//a]
    for m in (3,4):
        W = [[3*(i==j)-1 for j in range(m)] for i in range(m)]
        for A in combinations_with_replacement(D,m-1):
            a = [4]+list(A)
            for c in D:
                if sum(a)!=(m-3)*c or any((u-c)%(3*u) for u in a):
                    continue
                yield a,W,c,[-1]*m,[1-c//u for u in a]
    for u,v,w in product(D,repeat=3):
        if 4 not in (u,v,w) or v>w:
            continue
        if (2*(v+w))%u or (u-w)%(3*v) or (u-v)%(3*w):
            continue
        c = v+w-u
        if c not in D:
            continue
        W = [[1,2,2],[1,2,-1],[1,-1,2]]
        yield [u,v,w],W,c,[1,-1,-1],[(-u+2*v+2*w)//u,(u-w)//v,(u-v)//w]

def apply(W,a,I):
    return [sum(b*t*s for b,t,s in zip(a,row,I)) for row in W]

def markings(a,W,c,row):
    # P on neutral orbits. A degree of 18 cannot be neutral in P.
    slots = [(0,1) if (u%8 or u==-8) and u!=-2 else (0,) for u in a]
    for P in product(*slots):
        if not any(t and u==4 for t,u in zip(P,a)):
            continue
        deg = a if c is None else a+[c]
        y = apply(W if c is None else W+[row],a,P)
        if any(x%(u&-u) for u,x in zip(deg,y)):
            continue
        if len({(x//(u&-u))%2 for u,x,t in zip(a,y,P) if t})==1:
            yield P

def run():
    out = set()
    for a,W,c,row,r in shapes():
        marks = list(markings(a,W,c,row))
        if not marks:
            continue
        for U in product(*[(0,1) if u%5 else (0,) for u in a]):
            if not any(U):
                continue
            y = apply(W,a,U)
            if any(x%5 for u,x in zip(a,y) if not u%5):
                continue
            for L in (1,2,3,4):
                codes = [(L*x*pow(3*u,-1,5)%5,t*pow(L,-1,5)%5)
                         if u%5 else None for u,x,t in zip(a,y,r)]
                if any(b and z!=(3,0) for b,z in zip(U,codes)):
                    continue
                if X not in codes:
                    continue
                for P in marks:
                    for u,b,z in zip(a,P,codes):
                        if not b or u!=4 or (z!=X and not (z in Z and L==2)):
                            continue
                        out.add((L,tuple(a),P,U,tuple(codes)))
    for record in sorted(out):
        print(*record)
    print('Records',len(out))

if __name__=='__main__':
    run()
