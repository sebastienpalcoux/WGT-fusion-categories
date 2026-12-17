"""Exact generation of the signed dyadic matrices of valuation six."""

from itertools import combinations_with_replacement as multisets
from itertools import product, permutations

F = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
I = ((1,0,0), (0,1,0), (0,0,1))


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def multiply(A,B):
    return tuple(tuple(dot(row,c) for c in zip(*B)) for row in A)


def fixed_starts():
    for v in product(range(-2,3),repeat=6):
        a,b,c,i,j,k=v
        if (a+b+c)%2==0:
            continue
        A=((a,i,j),(i,b,k),(j,k,c))
        S=multiply(A,A)
        left=[4-S[t][t] for t in range(3)]
        for n in range(min(left)+1):
            for roots in multisets(F,n):
                if any(S[t][j]+sum(u[t]*u[j] for u in roots)
                           for t,j in ((0,1),(0,2),(1,2))):
                    continue
                opts=[]
                for e,bound in zip(I,left):
                    h=bound-n
                    part=[]
                    for n4 in range(1+h//4):
                        for n2 in range(1+(h-4*n4)//2):
                            n1=h-4*n4-2*n2
                            part.append([(e,4)]*n4+[(e,2)]*n2+[(e,1)]*n1)
                    if h==4:
                        part.append([(tuple(2*x for x in e),1)])
                    opts.append(part)
                for p in product(*opts):
                    pairs=[(u,1) for u in roots]+sum(p,[])
                    if pairs:
                        U,r=zip(*pairs)
                    else:
                        U,r=(),()
                    yield A,U,r


def moving_starts():
    options=[]
    for c,d in ((0,1),(2,1),(-2,1),(1,0),(0,2)):
        for r in (1,2,4,8):
            if r*(c*c+2*d*d)<=8 and (d or r>1):
                options.append((c,d,r))

    def multis(start=0,seq=(),x=0,y=0,z=0,n=0,n_mid=0):
        if n_mid%2:
            yield seq,x,y,z
        for t in range(start,len(options)):
            c,d,r=options[t]
            if x+r*c*c<=8 and y+r*d*d<=4 and n+r<=11:
                yield from multis(t,seq+((c,d,r),),x+r*c*c,y+r*d*d,
                                  z+r*c*d,n+r,n_mid+r*(d!=2))
    vectors=list(multis())
    for p,j,l in product(range(-7,8,2),repeat=3):
        if (p-j)%4 or (j-l)%4 or (p-l)%8:
            continue
        A=(((p-2*j+l)//8,(p-l)//8), ((p-l)//4,(p+2*j+l)//4))
        S=multiply(A,A)
        for v,x,y,z in vectors:
            if 2*S[0][0]+x!=8 or S[1][1]+y!=4 or S[1][0]+z:
                continue
            if p*p+j*j+(p+j)**2//2+16+4*sum(m*(c+d)**2 for c,d,m in v)!=64:
                continue
            yield A,tuple((c,d) for c,d,r in v),tuple(r for c,d,r in v)


def graphs(A,U,r,moving):
    """Enumerate B by rows, using four times each quadratic expression."""
    weights=(2,4) if moving else (4,4,4)
    def inner4(a,b):
        return sum(w*x*y for w,x,y in zip(weights,a,b))
    n=len(r)
    def rows(i):
        target=tuple(-dot(U[i],c) for c in zip(*A))
        left=16-r[i]*inner4(U[i],U[i])
        v=[0]*n
        def extend(j,remaining,x):
            if not remaining or j==n:
                if not remaining and not any(x):
                    yield tuple(v)
                return
            yield from extend(j+1,remaining,x)
            mag=r[j] if min(r[i],r[j])==1 else r[j]//2
            cost=4*r[i]*mag*mag//r[j]
            if cost<=remaining:
                for v[j] in (mag,-mag):
                    y=tuple(a-v[j]*b for a,b in zip(x,U[j]))
                    yield from extend(j+1,remaining-cost,y)
                v[j]=0
        yield from extend(0,left,target)
    R=[tuple(rows(i)) for i in range(n)]
    if not all(R):
        return
    order=sorted(range(n),key=lambda i:len(R[i]))
    B=[None]*n

    def rec(a):
        if a==n:
            yield tuple(B)
            return
        i=order[a]
        prior=order[:a]
        for row in R[i]:
            if any(row[j]*r[i]!=B[j][i]*r[j] for j in prior):
                continue
            if any(inner4(U[i],U[j])+sum(4*row[k]*B[j][k]//r[k] for k in range(n))
                   for j in prior):
                continue
            if not moving:
                # Exchangeable unassigned positions can be ordered.
                last={}
                for j in order[a+1:]:
                    key=(U[j],r[j],tuple(B[k][j] for k in prior))
                    if last.get(key,row[j])>row[j]:
                        break
                    last[key]=row[j]
                else:
                    B[i]=row
                    yield from rec(a+1)
                continue
            B[i]=row
            yield from rec(a+1)
    yield from rec(0)


def expand(A,U,moving):
    # Embed the two invariant moving coordinates as (t_1,t_1,t_3).
    if not moving:
        return A,U
    (a,b),(c,d)=A
    return ((a,0,b),(0,a,b),(c,0,d)),tuple((i,0,j) for i,j in U)


def canonical(U,r,B):
    order={}
    for i,t in enumerate(zip(U,r)):
        order.setdefault(t,[]).append(i)
    return min(tuple(B[i][j] for i in p for j in p)
               for blocks in product(*(permutations(s) for s in order.values()))
               for p in (sum(blocks,()),))


def generate():
    for mode,starts in [('fixed',fixed_starts),('moving',moving_starts)]:
        seen=set()
        n0=n1=0
        moving=mode=='moving'
        with open(mode+'-principal.dat','w') as main, open(mode+'.dat','w') as mixed:
            for A,U,r in starts():
                X,Y=expand(A,U,moving)
                for B in graphs(A,U,r,moving):
                    row=(len(r),*sum(X,()),*sum(Y,()),*r,*sum(B,()))
                    if not moving or (sum(r) in (1,9) and all(d!=2 for c,d in U)):
                        print(*row,file=main)
                        n0+=1
                    if not moving:
                        key=(A,U,r,canonical(U,r,B))
                        if key in seen:
                            continue
                        seen.add(key)
                    print(*row,file=mixed)
                    n1+=1
        print(mode,'matrices',n0,n1,flush=True)
        assert (n0,n1)==((104,140) if moving else (3064,1658))


if __name__=='__main__':
    generate()
