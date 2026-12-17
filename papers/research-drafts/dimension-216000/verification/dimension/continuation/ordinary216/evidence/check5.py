"""Independent check of the last five neutral obstructions. No project imports."""
from math import gcd, lcm, isqrt
from itertools import product
P = {
2815: '19 3 0 1 4 1 1 4 1 2 2 1 -1 0 1 0 0',
2833: '19 4 0 1 4 1 1 4 1 2 1 1 2 1 1 -1 0 0 1 0 0 1 -1 1',
2889: '19 5 0 1 2 0 1 2 1 1 2 1 1 2 1 2 2 1 0 -1 0 0 1 0 -1 0 1 0 0 1 0 0',
2980: '19 6 0 1 2 0 1 2 1 1 2 1 1 2 1 2 1 1 2 1 1 0 -1 0 0 0 1 0 -1 0 0 1 0 0 0 1 0 0 1 -1 1',
4111: '7 3 0 1 4 2 1 4 -2 1 4 1 1 -1 0 1 1',
}

def psd(R):
    while R:
        if R[0][0]<0: return False
        if not R[0][0]:
            if any(R[0]): return False
            R=[r[1:] for r in R[1:]]
        else:
            R=[[R[0][0]*a-r[0]*b for a,b in zip(r[1:],R[0][1:])] for r in R[1:]]
    return True

def check(i):
    A,n,*raw=map(int,P[i].split())
    N=range(n+1)
    a=[0]+raw[:3*n:3]
    k=[0]+raw[1:3*n:3]
    w=[1]+raw[2:3*n:3]
    Hz=iter(raw[3*n:])
    B=[[0]*(n+1) for _ in N]
    B[0][0]=A
    for r in range(1,n+1):
        B[0][r]=3*k[r]*w[r]
        B[r][0]=3*k[r]
        for c in range(r,n+1):
            v=(next(Hz)+(c==r))*9
            B[r][c]=v
            B[c][r]=v*w[r]//w[c]
    assert next(Hz,None)==None
    d=[1]+[(-375 if not a[j] else 192 if k[j]==1 else -48) for j in range(1,n+1)]
    y=[-1197]+[(875 if not a[j] else 896 if k[j]==1 else 16) for j in range(1,n+1)]
    if i==4111:
        d=[1,-375,-96,-24]
        y=[-77,-125,192,-112]
    Z=[w[r]*(d[r]-sum(B[r][j]*y[j] for j in N)) for r in N]
    W=[w[r]*(243*y[r]+18*d[r]-sum(B[r][j]*d[j] for j in N)) for r in N]
    R=[[w[r]*(243*(r==c)+18*B[r][c]-sum(B[r][j]*B[j][c] for j in N)) for c in N] for r in N]
    def sub(R,v,m):
        return [[R[r][c]-m*v[r]*v[c] for c in N] for r in N]
    upper=[isqrt(R[j][j]) for j in N]
    atoms=[]
    for ell in range(1,upper[0]+1):
        if ell%9==0:continue
        opts=[[ell]]
        for j in range(1,n+1):
            opts.append([x for x in range(-upper[j],upper[j]+1) if (x-3*w[j]*A*k[j]*ell)%9==0])
        for v in product(*opts):
            if sum(d[j]*v[j] for j in N)%10:continue
            m=lcm(*(3*w[j]//gcd(v[j],3*w[j]) for j in range(1,n+1)))
            if psd(sub(R,v,m)): atoms.append((v,m))
    def covers(R,start=0,L=()):
        if not R[0][0]:
            if not any(any(r) for r in R):yield L
            return
        for j in range(start,len(atoms)):
            v,m=atoms[j]
            C=sub(R,v,m)
            if psd(C):yield from covers(C,j,L+((v,m),))
    slope=-3 if i==4111 else 3
    value=Z[1]+slope*Z[0]
    gs=set()
    number=matched=0
    for F in covers(R):
        number+=1
        cols=[]
        for v,m in F:
            l=v[0]; z=3 if l%3==0 else 1
            D=[e*z*2**a*5**b for a,b,e in product(range(1,7),range(1,4),(-1,1))
                if (e*2**a*5**b-A*l//z)%3==0 and ((a,b)!=(6,3) or l==z)]
            cols.append(([x*m for x in v],D))
        cols.sort(key=lambda t:-sum(x**2 for x in t[0]))
        low,high=[[0]*(n+1)],[[0]*(n+1)]
        for v,D in reversed(cols):
            low.append([h+min(a*t for t in D) for a,h in zip(v,low[-1])])
            high.append([h+max(a*t for t in D) for a,h in zip(v,high[-1])])
        def rec(W,j=0,M=()):
            nonlocal matched
            t=len(cols)-j
            if any(not low[t][u]<=W[u]<=high[t][u] for u in N):return
            if t:
                v,D=cols[j]
                for e in D:
                    h=abs(e) if e%3 else abs(e)//3
                    rec([x-e*z for x,z in zip(W,v)],j+1,M+([h*z for z in v],))
                return
            matched+=1
            g=gcd(*(v[1]+slope*v[0] for v in M))
            assert g>0 and value%g
            gs.add(g)
        rec(W)
    assert matched
    print(i,len(atoms),number,matched,'Z1%+dZ0'%slope,value,'gcd',sorted(gs))

if __name__=='__main__':
    assert __debug__
    for i in P:check(i)
