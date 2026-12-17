from itertools import product, permutations, combinations_with_replacement as cwr
O={9}|{3**a*5**b for a in range(3) for b in (1,2,3)}
B=[x*y for x in O for y in (-1,1)]
for h in (2,4):
    print(h,[r for r in cwr(sorted(B),h) if sum(r)%144==0 and sum(r)%5==2])
from functools import lru_cache

def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mv(A,x): return tuple(dot(row,x) for row in A)
def mm(A,B): return tuple(mv(tuple(zip(*B)),row) for row in A)
def scale(A,t): return tuple(tuple(t*x for x in row) for row in A)
def eye(n): return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))
def trace(A): return sum(row[i] for i,row in enumerate(A))
def nz(A): return any(any(row) for row in A)
def norm(c,m): return sum(2*x*x//t for x,t in zip(c,m))
def opts(u,t):
    if u==2 and t==2: return (-1,2)
    return (t,-2*t)
def matrices(m):
    r=len(m)
    G=[g for g in permutations(range(r)) if tuple(m[j] for j in g)==m]
    seen=set()
    A=[[0]*r for _ in m]
    def rec(i):
        if i==r:
            M=tuple(map(tuple,A))
            if M in seen or mm(mm(M,M),M)!=scale(M,9): return
            H=[]
            for g in G:
                B=tuple(tuple(M[j][k] for k in g) for j in g)
                seen.add(B)
                if B==M: H.append(g)
            yield M,H
            return
        for row in product(*(opts(m[i],t) for t in m[i:])):
            A[i][i:]=row
            if m[i]*norm(A[i],m)>18: continue
            for j in range(i+1,r): A[j][i]=A[i][j]*m[i]//m[j]
            yield from rec(i+1)
    yield from rec(0)

def parity(A,m):
    for i,(row,u) in enumerate(zip(A,m)):
        if u==1: continue
        h=sum((x-int(i==j))%2 for j,(x,t) in enumerate(zip(row,m)) if t==2)
        if h not in (0,4): return False
    return True
def act(m,M,s):
    r=len(m)
    G=tuple(tuple((9*int(i==j)+3*s*x)*m[i]
                  for j,x in enumerate(row)) for i,row in enumerate(M))
    if not nz(G): return [()]
    choices=[[x for x in range(-6,7) if (x-t)%3==0 and x*x<=G[j][j]]
             for j,t in enumerate(m)]
    def inner(c,d): return sum(2*x*y//t for x,y,t in zip(c,d,m))
    rows=[]
    for c in product(*choices):
        if mv(tuple(zip(*M)),c)!=tuple(3*s*x for x in c): continue
        for t in (1,2):
            if any(t*x%u for x,u in zip(c,m)): continue
            h=t*norm(c,m)
            if h%6==0 and s*(3-h//6) in opts(t,t): rows.append((c,t))
    def rec(R,i,Y):
        if not nz(R):
            A=tuple(tuple(s*(3*int(j==k)-w*inner(c,d)//6)
                      for k,(d,w) in enumerate(Y)) for j,(c,t) in enumerate(Y))
            if parity(A,[t for c,t in Y]): yield Y
            return
        for j in range(i,len(rows)):
            c,t=rows[j]
            if any(a[l]<t*c[l]**2 for l,a in enumerate(R)): continue
            T=tuple(tuple(a-t*x*y for a,y in zip(row,c))
                    for row,x in zip(R,c))
            if any(T[l][l]*T[k][k]<T[l][k]**2
                   for l in range(r) for k in range(l)): continue
            for d,w in Y:
                h=-s*inner(c,d)
                if t*h%6 or w*h%6: break
                if t*h//6 not in opts(w,t) or w*h//6 not in opts(t,w): break
            else: yield from rec(T,j,Y+((c,t),))
    return list(rec(G,0,()))

from collections import Counter
D=[2**i*5**j for i in range(5) for j in range(4) if i+j]
D=[a if a%3==1 else -a for a in D]
pats=[(3,0),(1,1),(6,0),(4,1),(2,2),(0,3),(1,4),(0,6)]
def models():
 for n,p in pats:
    m=(1,)*n+(2,)*p
    for M,H in matrices(m):
        if mm(M,M)==scale(eye(len(m)),9):
            if not parity(M,m): continue
            pairs=[(u,v) for u,v in product(act(m,M,1),act(m,M,-1))
                               if 3*(len(u)-len(v))==trace(M)]
            if not pairs: continue
            yield n,p,m,M,H,pairs
        elif len(m)==3 and n in (0,3) and all(sum(row)==0 for row in M):
            yield n,p,m,M,H,None
def all_choices(M,H,pairs,marks=(-8,40,-200)):
 n=len(M)
 for i in range(n):
    if i!=min(g[i] for g in H):continue
    p=[i]+[j for j in range(n) if j!=i]
    G=[g for g in H if g[i]==i];k=p[-1]
    @lru_cache(None)
    def can(s): return [x for x in D if (s+M[k][k]*x)%(9*x)==0]
    for u in product(marks,*([D]*(n-2))):
        X=[0]*n
        for j,x in zip(p,u): X[j]=x
        for t in (can(dot(M[k],X)) if pairs else [-sum(X[l] for l in p[:-1])]):
            X[k]=t
            if t not in D:continue
            if pairs and any(z%(9*y) for z,y in zip(mv(M,X),X)):continue
            a=tuple(X)
            if all(tuple(a[j] for j in g)>=a for g in G): yield i,a
def full(m,U,V):
    return (scale(eye(len(m)),3)+tuple(c for c,t in U)
            +scale(tuple(c for c,t in V),-1))
def opposite(m,U,f,s):
    b=f[len(m):]
    return b[len(U):] if s==1 else b[:len(U)]
def part(m,M,pairs,i,a):
 for sign in [1,-1]:
    if pairs:
        seq=[]
        for U,V in pairs:
            T=full(m,U,V)
            b=mv(T,a)
            if any(x%3 or x//3 not in D for x in b): continue
            f=tuple(x//3 for x in b)
            if any(x%10 for x in opposite(m,U,f,sign)):continue
            seq.append((U,V))
        if not seq:continue
    for u in product(*[(0,1) if x%8 else (0,) for x in a]):
        if not any(u):continue
        b=tuple(x*y for x,y in zip(a,u))
        jz=mv(M,b)
        if any(y%(x&-x) for x,y in zip(a,jz)):continue
        if jz[i]%16==0:continue
        if any(y%(2*(x&-x))==0 for x,y,h in zip(a,jz,u) if h):continue
        yield sign,tuple(j for j,h in enumerate(u) if h),seq if pairs else ()
def query():
    count=Counter()
    for n,p,m,M,H,pairs in models():
        if not pairs and any(abs(r[j])!=2 for j,r in enumerate(M)): continue
        for i,a in all_choices(M,H,pairs,(4,)):
            for s,P,C in part(m,M,pairs,i,a):
                if any((s*y-3*x)%5 for y,x in zip(mv(M,a),a)): continue
                if -2 in a:continue
                if i in P:continue
                choices=[(1,) if j==i else (0,1) if x==-20 and j not in P
                         else (0,) for j,x in enumerate(a)]
                for J in product(*choices):
                    size=dot(m,J)
                    if size>8 or sum(t*y for t,y,x in zip(m,J,a)if x==4)>2:continue
                    v=mv(M,[h*(1 if x>0 else -1)for h,x in zip(J,a)])
                    if any(h and s*y!=(2 if x>0 else -2) for h,y,x in zip(J,v,a)):continue
                    cost=sum(m[j]*v[j]**2 for j in P)
                    if cost>16:continue
                    count[(tuple(a[j]for j in P),tuple(a[j]for j,x in enumerate(J)if x),cost)]+=1

                    assert (n,p)==(1,4) and m[i]==2 and sum(J)==1
                    assert all(a[j]%8==4 for j in P)
                    if all(v[j]%2==0 for j in P):
                        assert len(P)==1 and m[P[0]]==1
                        assert a[P[0]]==4 and abs(v[P[0]])==2
    print('degree 36',sum(count.values()),'cases')
    assert sum(count.values())==19
query()
def projected():
    counts=Counter()
    for n,p,m,M,H,pairs in models():
        if not pairs and any(abs(r[j])!=2 for j,r in enumerate(M)): continue
        for i,a in all_choices(M,H,pairs):
            for s,P,C in part(m,M,pairs,i,a):
                if any((s*y-3*x)%5 for y,x in zip(mv(M,a),a)): continue
                if a[i]==-8:
                    assert s*M[i][i]==2
                    assert all(s*M[j][i]==-1 for j,y in enumerate(a)
                               if y in (40,-200))
                    assert all(s*M[j][i]==-1 for j in P)
                    if -2 in [a[j]for j in P]:
                        for j,y in enumerate(a):
                            if y in (40,-200):
                                assert all(
                                           s*M[k][j]*m[k]==-m[j] for k in P)
                    continue
                if any(a[j]==-2 for j in P): continue
                choices=[(1,) if j==i else (0,1) if x==a[i] and m[j]==m[i]
                         else (0,) for j,x in enumerate(a)]
                for J in product(*choices):
                    size=dot(m,J)
                    if sum(J)>2: continue
                    v=mv(M,J)
                    if any(h and s*y!=2 for h,y in zip(J,v)):continue
                    cost=sum(m[j]*v[j]**2 for j in P)
                    if cost>8:continue
                    assert cost>=2*size
                    counts[(a[i],m[i],sum(J),cost)]+=1
                    if cost>2*size:continue
                    assert sum(J)==1
                    assert all(s*M[j][i]==-1 for j in P)
                    T=sorted(a[j] for j in P for _ in range(m[j]))
                    if T[0]==T[-1]:
                        assert abs(T[0]) in (4,20,100)
                    else:
                        assert (T[0],T[-1]) in [(-50,10),(-50,250)]
                        assert len(P)==2
                        assert all(m[j]==m[i] for j in P)
                        u=tuple((1 if a[j]==-50 else -1) if j in P else 0
                                for j in range(len(m)))
                        assert mv(M,u)==tuple(s*3*y for y in u)
                    if m[i]==2:
                        assert s==1 and (n,p) in [(0,3),(1,4)]
                        assert all(m[j]==2 for j in P)
                        assert all(M[j][j]==2 for j,t in enumerate(m) if t==2)
    print('two larger positions',sorted(counts.items()))
projected()
def testfixed():
 cnt=Counter()
 for n,p,m,M,H,pairs in models():
    if n+2*p<5 or not n:continue
    for i in range(n):
        if any(g[i]<i for g in H):continue
        for u in product(*[(0,)if j==i else (0,1,2) for j in range(len(m))]):
            h,k=[sum(t for t,a in zip(m,u)if a==b)for b in (1,2)]
            if h not in (2,4)or k not in (2,4):continue
            z=tuple(2 if j==i else (0,8//h,-4//k)[a] for j,a in enumerate(u))
            for s in (-1,1):
                if mv(M,z)!=tuple(3*s*x for x in z):continue
                cnt['eigen']+=1
                S=[(-125,) if j==i else (D,(4,),(-50,))[a] for j,a in enumerate(u)]
                for a in product(*S):
                    if any(z%(9*y)for z,y in zip(mv(M,a),a)):continue
                    cnt['degree']+=1
                    raise ValueError((n,p,a,z))
 print(cnt)
if __name__=='__main__':testfixed()

from itertools import product,combinations_with_replacement
D = [3**i*5**j for i in (1,2,3) for j in (1,2,3)]
F = [s*2*3**i*5**j for s in (-1,1)
     for i in range(4) for j in (1,2,3)]
U = [(d,p) for d in F for p in (0,1) if not p or d%9]
A = (1,-1,3,-3)
for e,u,v,b,h in product(A,A,A,(-2,0,2),(-2,0,2)):
    if 1-e+u-v!=2*b or 1-e-u+v!=2*h:continue
    r = 15-e*e-u*u-v*v-b*b-h*h
    if r<0:continue
    for a in combinations_with_replacement(U,r//4):
        if 1+e*e+2*u*v+2*b*h>0 and not any(
              d==-t for d,p in a for t,z in a):continue
        for y,q in product(D,(0,1)):
            if y%125==0 or (q and not y%9):continue
            t = 1+50*(b+h)
            w=t+1125*e+(u+v)*y+144+2*sum(d for d,p in a)
            if w%17280:continue
            if (t+(u+v)*y*q+2*sum(d*p for d,p in a))%27:continue
            assert w==0
            assert e==-1 and u==-v and sorted((b,h))==[0,2]
            assert sorted(a)==[(-10,1),(450,0)]
