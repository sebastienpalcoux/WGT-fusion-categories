"""Projections onto the principal 3-block when all five-free labels are dyadically neutral."""
from itertools import combinations_with_replacement, product

D = [2**i * 5**j for i in range(6) for j in range(4) if i+j]
D = sorted(d if d%3 == 1 else -d for d in D)

def shapes():
    # Signed neutral degrees, neutral orbit sums of 3W,
    # a signed active degree and its row sums, ratios Wd/d.
    for a in D:
        if 8%a or 2*a%4:
            continue
        z = [(-4-2*a)//3, (-8-a)//3]
        if z[0]%4 or z[1]%a:
            continue
        # The additional active rows are supplied by shapes2.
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


def shapes2():
    for a,W,c,row,r in shapes():
        if -2 in a:continue
        if len(a)==2:
            c=-sum(a)
            if c not in D:continue
            active=[[1,1]]
            yield '2',a,W,c,active,[c],r
            if -2*c in D:
                yield '22',a,W,c,active+[[-2,-2]],[c,-2*c],r
        elif row[0]==-1:yield '6',a,W,c,[row],[c],r
        else:yield '9',a,W,c,[row],[c],r
    yield '1',[4],[[-1]],4,[[-1]],[4],[-3]
    yield '11',[4],[[-1]],4,[[-1],[2]],[4,-8],[-3]
    for t in D:
        if t%4:continue
        c=t//4
        yield 'W',[4,4],[[1,2],[1,2]],t,[[1,-1]],[t],[1+2*c,1-c]

def configs():
    for name,a,W,c,row,act,r in shapes2():
        marks=list(markings(a,W,c,row[0]))
        if not marks:continue
        for U in product(*[(0,1) if u%5 else (0,) for u in a]):
            if not any(U):continue
            for L in range(1,5):
                if any((t-u*L)%5 for x,t,u in zip(a,r,U) if x%5):continue
                y=apply(W+row,a,U)
                if any((L*t-3*x)%5 for x,t in zip(a+act,y)):continue
                for P in marks:
                    if any(u==-8 and p and not t for u,p,t in zip(a,P,U)):continue
                    mu=next(x//(u&-u)%2 for u,x,t in zip(a,apply(W,a,P),P)if t)
                    yield name,L,mu,a,c,P,U,W,row,act

def testzero(x):return x%32==0 or x%16==0 and x%5!=0

def solve(name,L,mu,a,c,P,U,W,row,act):
    n=len(a)
    # t=K d_Q ; u=K d_{Q cap U} on neutral positions 
    for u in product(*[(0,) if testzero(x)else range(5) for x in a]):
        if not any(u[j] and a[j]==4 and P[j] for j in range(n)):continue
        if any(v!=3 for v,h,w in zip(u,P,a)if h and w==-8):continue
        t=[2*L*y%5 for y in apply(W+row,u,[1]*n)]
        if any(x!=y and h for x,y,h in zip(u,t,P)):continue
        if any(t[j] and testzero(x) for j,x in enumerate(a+act)):continue
        if L!=1 or any(v%5 for v in act):
            # invariant relations
            if name in ['6','2','22'] and len({x for x,h in zip(u,P) if h})>1:continue
            if name=='9':
                # u0 dot = sign-weighted equations 1*u0+2*ui
                if P[0] and any(P[i] and (u[0]+2*u[i])%5 for i in (1,2)):continue
                if P[1] and P[2] and u[1]!=u[2]:continue
            if name=='W' and all(P) and (u[0]+2*u[1])%5:continue
        yield u,t

def packet(name,L,mu,a,c,P,U,W,row,act):
    if name in ['1','11','2','22','W']:return True
    if name=='6' and L==1:return True
    if name=='9' and L==1:
        if P[0] and (not c%8 or (P[1] or P[2])):return True
    return False
if __name__=='__main__':
    # Print the distinct signed lists before the last exclusions.
    buckets={}
    for p in configs():
        name,L,mu,a,c,P,U,W,row,act=p
        sols=list(solve(*p))
        if not sols:continue
        if name=='6':
            # Allow the exceptional active copy to appear in any position.
            z=a[:]
            if len(a)==4 and c in a:z.remove(c)
            key=(L,name,tuple(sorted(z)))
        elif name=='9':
            key=(L,name,(a[0],)+tuple(sorted(a[1:])))
        else:key=(L,name,tuple(a))
        vals=buckets.setdefault(key,[set(),set(),set()])
        vals[0].add(tuple(P))
        vals[1].add(tuple(U))
        vals[2].add(c)
    def words(v):
        return ','.join(''.join(str(d)for d in x)for x in sorted(v))
    for (L,name,a),(P,U,C)in sorted(buckets.items()):
        print('lambda',L,'shape',name,'a',a,'c',sorted(C),'P',words(P),'U',words(U))
    print('After the stated eliminations')
    records=set()
    for p in configs():
        name,L,mu,a,c,P,U,W,row,act=p
        sols=list(solve(*p))
        if not sols or packet(*p):continue
        # Put a four in the first pair where possible.
        perm=list(range(len(a)))
        if name=='9' and a[1]!=4:perm=[0,2,1]
        key=(L,name,tuple(a[j]for j in perm),c,tuple(P[j]for j in perm),tuple(U[j]for j in perm),mu)
        records.add(key)
    for key in sorted(records):print(*key)
    print('records',len(records))
