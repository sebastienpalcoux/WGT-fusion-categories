"""Six fours at support (2,3,5,13) with a single packet at thirteen.
All tests in this file are independent of any bound on rank.
"""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm, prod

# Integer moments on an odd triple as in fusion713.py.
PAIR=tuple(combinations(range(3),2))


def candidates(triple):
    d=tuple(map(abs,triple))
    rng=[range(1,gcd(d[i],d[j])) for i,j in PAIR]
    for u in product(*rng):
        # Q[X][0] is the vacuum character, Q[X][1+Z] = S_XZ / d_Z.
        Q=[[x,0,0,0] for x in d]
        for (i,j),e in zip(PAIR,u):
            g=gcd(d[i],d[j])
            Q[i][1+j]=(d[i]//g)*(g-2*e)
            Q[j][1+i]=(d[j]//g)*(g-2*e)
        for i,row in enumerate(Q):
            rem=-sum(a*x for a,x in zip((1,*triple),row))
            # The diagonal coordinate is still zero.
            value,r=divmod(rem,triple[i])
            if r or not -d[i]<value<d[i] or value%2!=1:break
            row[1+i]=value
        else:
            assert not any(moments(triple,Q,1))
            yield tuple(tuple(row) for row in Q)


def moments(triple,Q,k):
    for columns in combinations_with_replacement(Q,k):
        yield sum(a*prod(z) for a,*z in zip((1,*triple),*columns))




def val(m,p):
    assert m>0
    a=0
    while m%p==0:
        m//=p
        a+=1
    return a


def newlift(p,n,old,seed):
    a=val(5**n-1,3)
    b=val(3**n-1,5)
    R=3**a*5**b*gcd(3**n-1,5**n-1)
    assert R%(15*p)==0
    assert pow(3,a+n,R)==pow(3,a,R) and pow(5,b+n,R)==pow(5,b,R)
    olda=val(5**old-1,3)
    oldb=val(3**old-1,5)
    def reps(q,i,base):
        h=a if q==3 else b
        if seed is None:return range(base,n+h)
        r=olda if q==3 else oldb
        if i<r:return [i]
        return range(i,n+h,old)
    initial=product((-1,1),(-1,1),(-1,1),(0,),(0,),(0,),(0,))
    out=set()
    for e,f,g,V,U,R0,S in (initial if seed is None else seed):
        table=defaultdict(set)
        for r,s in product(reps(3,R0,1),reps(5,S,1)):
            z=g*pow(3,r,R)*pow(5,s,R)%R
            if (z+1)%p==0:table[z].add((r,s))
        for v,u in product(reps(5,V,1),reps(3,U,1)):
            x=e*p*pow(5,v,R)%R
            y=f*p*pow(3,u,R)%R
            if (x+1)%3 or (y+1)%5:continue
            for r,s in table[(-1-x-y)%R]:
                out.add((e,f,g,v,u,r,s))
    print('n, A, B, modulus, number of residues',n,a,b,R,len(out))
    return out

T=(-325,-351,675)
LOW=lcm(8,*T)


def lift():
    old,seed=1,None
    for n,count in zip((12,60,180,540,1620),(12,4,2,3,1)):
        seed=newlift(13,n,old,seed)
        old=n
        assert len(seed)==count
    assert seed=={(-1,-1,1,2,3,3,2)}
    assert 3<val(5**old-1,3)
    assert val(350,5)==2
    assert sum(T)==-1


def oddtables():
    C=list(candidates(T))
    counts=[prod(gcd(T[i],T[j])-1 for i,j in PAIR),len(C)]
    for k in (2,3):
        C=[Q for Q in C if all(z>=0 and z%(2*LOW)==0 for z in moments(T,Q,k))]
        counts.append(len(C))
    print('Initial, linear, quadratic, cubic',*counts)
    rows=[]
    for Q in C:
        H=gcd(*moments(T,Q,2),*moments(T,Q,3))
        assert H>0
        for a,b,c in product(range(3,val(H,2)),range(3,val(H,3)+1),range(2,val(H,5)+1)):
            M=2**a*3**b*5**c*13
            assert M%LOW==0 and H%(2*M)==0
            if M//13%13 in (1,12):rows.append((M,Q))
    print('Packet congruence',len(rows),'different tables',len(set(q for M,q in rows)))
    # At each M and each choice of Y the diagonal Q_YY determines Q uniquely.
    for y in range(3):
        assert len({(M,q[y][1+y]) for M,q in rows})==len(rows)
    return rows


def alt(q,i,y,M):
    # The row of degree |T_i| over an alternative triple.
    r=list(q[i])
    assert i!=y
    X=abs(T[i])
    k=3-y-i
    g=gcd(T[k],X)
    for e in range(1,g):
        r[k+1]=X//g*(g-2*e)
        r[i+1]=0
        v,m=divmod(-sum(a*b for a,b in zip((1,*T),r)),T[i])
        if m or abs(v)>=X or not v%2:continue
        r[i+1]=v
        rows=q+(tuple(r),)
        if any(z<0 or z%(2*M) for z in (*moments(T,rows,2),*moments(T,rows,3))):continue
        yield tuple(r)


def cross():
    rows=oddtables()
    common=[]
    final=set()
    for M,q in rows:
        for y,r in enumerate(q):
            v=r[0]+r[1+y]
            w=sum(r)-v
            if v+3*w<8 or (v+3*w-8)%16 or v-w<0 or (v-w)%16:continue
            if next(moments(T,(r,),3))%(4*M):continue
            common.append((M,y,q))
            for i in range(3):
                if i!=y:assert list(alt(q,i,y,M))==[q[i]]
            if any(next(moments(T,(r,),3))%(4*M) for r in q):continue
            final.add((M,q))
    print('Common Y',len(common),'final (M,Q)',sorted(final))
    assert {(M,q[0][1]) for M,q in final}=={(561600,109),(1263600,1)}
    return sorted(final)


def traces(M,Q,d):
    # Fixed A,B,C and one even Z in H_13, with normalized row on A,B,C.
    R=Q[0]
    for x,y in product(range(-24,25),range(-26,27)):
        if (x*d)%25 or (y*d)%27:continue
        z=13*(x+y)-1
        if (z*d)%675 or abs(z)>=675:continue
        row=(d,d*x//25,d*y//27,d*z//675)
        def moment(i,j):
            return sum(t*r**i*q**j for t,r,q in zip((1,*T),R,row))
        if all(v>=0 and v%(2*M)==0 for v in (
                moment(1,1),moment(0,2),moment(2,1),moment(1,2),moment(0,3))):
            yield x


def choices(M,Q):
    # Signed sum and norm at thirteen, requiring omissions at three and five.
    assert M in (561600,1263600)
    a,b=val(M,2),val(M,3)
    candidates=[]
    X={675:(Q[0][3]//13,)}
    assert Q[0][3]%13==0
    for i,j,k in product(range(1,a+1),range(b+1),range(3)):
        d=2**i*3**j*5**k
        u=(-d+6)%13-6
        if (not j or not k) and i<3:continue
        if gcd(675,d)*2<=13 or abs(u)>3 or M//d<52:continue
        vals=set(traces(M,Q,d))
        if not vals:continue
        candidates.append((d,u))
        X[d]=tuple(sorted(vals))
    # Try degrees omitting three first, then those omitting five.
    candidates.sort(key=lambda t:(t[0]%3==0,t[0]%5==0,t))
    def gen(start,R,Z,stack):
        if not R:
            if (not Z and any(d%3 for d,u in stack) and any(d%5 for d,u in stack)):
                yield stack
            return
        for ii in range(start,len(candidates)):
            d,u=candidates[ii]
            if not any(t[0]%3 for t in stack) and d%3==0:continue
            if not any(t[0]%5 for t in stack) and d%3==0 and d%5==0:continue
            if u*u>R:continue
            if any(2*gcd(d,t[0])<=13 for t in stack):continue
            yield from gen(ii,R-u*u,Z-d*u,stack+[(d,u)])
    for h in (1,3):
        for row in gen(0,12-h,1-h*675,[(675,1)]*h):
            yield row,X


def powers(M,row,X):
    row=sorted(row,key=lambda t:(len(X[t[0]]),t[0]))
    def gen(i,w,marks):
        if i==len(row):
            if w[0]!=25:return
            if any((25**j-z)<0 or 13**j*(25**j-z)%(13*M) for j,z in enumerate(w,1)):return
            yield marks
            return
        d,u=row[i]
        for x in X[d]:
            if i and d==marks[-1][0] and x<marks[-1][2]:continue
            vals=tuple(z+d*u*x**j for j,z in enumerate(w,1))
            yield from gen(i+1,vals,marks+[(d,u,x)])
    yield from gen(0,(0,0,0),[])


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    lift()
    last=[]
    for M,Q in cross():
        rows=list(choices(M,Q))
        print('Packet choices',M,len(rows))
        for row,X in rows:
            last.extend((M,z) for z in powers(M,row,X))
    print('After powers',last)
    (M,positions),=last
    assert M==561600 and Counter(d for d,u,x in positions)==Counter({
        675:3,1600:2,1728:2,90:2,300:1,1080:2})
    # Principal at three must avoid 90 since v3=2 and orbit size at most two.
    assert all((1+1600*i+300*j)%27 for i in range(3) for j in range(2))


if __name__=='__main__':verify()
