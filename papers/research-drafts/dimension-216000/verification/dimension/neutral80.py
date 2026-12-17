"""Neutral ternary blocks meeting both specified five-block sets."""
from twocolor import shapes, dot, product, Counter
tests=[((3,0),(3,4),None), ((2,3),(0,3),None)]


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
            if len({(y//(u&-u))%2 for y,u,b in zip(g,a,P) if b})!=1: continue
            if len({(e//u)%2 for e,u,b in zip(z,a,P) if b})!=1: continue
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
                        yield H,X,r,L,R.pop(),h,j,origin,a,P,U,code,next((e//u)%2 for e,u,b in zip(z,a,P)if b),m,act

if __name__=="__main__":
    rows=Counter()
    for f in (4,-8):
        for H,X,_,L,w,h,j,o,a,P,U,C,e,m,act in scan(f):
            if 4 in a and -2 in a:
                continue
            if any(x==-8 and k and t and (1+z[0]-2*z[1])%5
                   for x,k,t,z in zip(a,P,U,C)):
                continue
            assert H==(3,0)
            assert e==int(j!=0) and h*j==0 and L==2 and w!=0
            rows[L,w,h,j,e]+=1
    for key,v in sorted(rows.items()):
        print(*key,v)
