"""Eliminate the four-fours case with five mixed and a seven packet.

The modular test uses signed degrees on six positions including a repeated
pair Y. Types U,V omit 3,5 respectively. A is odd. R permits full odd
support. Each record (s,d,x,y) represents s*2**d*3**x*5**y.
"""
from math import gcd
from functools import cache
from itertools import combinations_with_replacement as multicomb, product, combinations
from collections import defaultdict,Counter


def valuation(n,p):
    i=0
    while n%p==0:
        i+=1
        n//=p
    return i
@cache
def levels(n):
    if n<=3240:
        a,b=3**n-1,5**n-1
        i,j=valuation(b,3),valuation(a,5)
        W=gcd(a,b)*3**i*5**j
    else:
        factors={9720:9721,29160:58321,87480:87481,262440:131221,
            787320:196831,2361960:472393,7085880:1,21257640:170061121}
        W,i,j=levels(n//3)
        W*=3*factors[n]
        i+=1
    assert W%7==0 and W%8==0
    assert pow(3,n+i,W)==pow(3,i,W) and pow(5,n+j,W)==pow(5,j,W)
    return W,i,j

def val(T,W):
    s,d,x,y=T
    return s*2**d*pow(3,x,W)*pow(5,y,W)%W

def first(alpha=3,n=36):
    W,i,j=levels(n)
    @cache
    def terms(S):
        if S=='A':dr=(0,)
        elif S[0]=='Y':dr=(alpha-1,)
        elif S=='U':dr=range(2,alpha+1)
        elif S=='V':dr=range(2,alpha+1)
        else:dr=range(0,alpha+1)
        no3=S[-1]=='U';no5=S[-1]=='V'
        out=[]
        for d in dr:
            if (no3 or no5) and d<2:continue
            xs=(0,) if no3 else range(2 if no5 or d==0 else 1,n+i)
            ys=(0,) if no5 else range(1,n+j)
            for x,y in product(xs,ys):
                v=2**d*3**x*5**y%W
                if v%7 in (1,6):
                    s=1 if v%7==6 else -1
                    out.append((s*v%W,(s,d,x,y)))
        return out
    full=terms('R')+terms('U')+terms('V')
    A,U,V=map(terms,'AUV')
    print('sizes',n,alpha,len(A),len(U),len(V),len(full),W)
    old=set()
    def insert(y,a,b,c,d):
        if sum(t[1]==0 for t in (a,b,c,d))%2==0:return
        row=(y,*sorted((a,b,c,d)))
        if row in old:return
        old.add(row)
    # Y with full odd support. A,U,V and any remaining even degree.
    pairs=defaultdict(list)
    for (a,u),(b,v) in product(A,U):pairs[(a+b)%W].append((u,v))
    for (c,w),(y,t) in product(V,terms('YR')):
        h=(1-c-2*y)%W
        for d,x in full:
            if x[1] and (key:=(h-d)%W) in pairs:
                for u,v in pairs[key]:insert(t,u,v,w,x)
    print('full',len(old))
    for P,T in [('YU',V),('YV',U)]:
        pairs=defaultdict(list)
        for (a,u),(b,v),(y,t) in product(A,T,terms(P)):
            pairs[(1-a-b-2*y)%W].append((u,v,t))
        if not pairs:continue
        for (c,w),(d,x) in multicomb(full,2):
            if (key:=(c+d)%W) not in pairs:continue
            for u,v,t in pairs[key]:insert(t,u,v,w,x)
        print(P,len(old))
    return old

def filterrows(rows,alpha,n):
    W,i,j=levels(n)
    out=set()
    reasons=Counter()
    for row in rows:
        vs=[val(t,W) for t in row]
        if len(set(vs))==5 and 2*row[0][0]+sum(t[0] for t in row[1:]):
            reasons['signs']+=1
            continue
        odds=sum(v for v,t in zip(vs[1:],row[1:]) if t[1]==0)
        op=[v for v,t in zip(vs[1:],row[1:]) if 0<t[1]<=alpha-2]
        if not any((odds+sum(z*v for z,v in zip(zs,op))-1)%(2**alpha)==0 for zs in product((0,1),repeat=len(op))):
            reasons['trace']+=1
            continue
        if any(2*gcd(u,v,4*9*5)<=7 for u,v in combinations(vs,2)):
            reasons['gcd']+=1
            continue
        out.add(row)
    print('filtered',len(out),reasons)
    return out

def lift(rows,m,n):
    l,a,b=levels(m);W,i,j=levels(n)
    assert W%l==n%m==0
    @cache
    def increase(t):
        s,d,x,y=t
        xs=range(x,n+i,m) if x>=a else (x,)
        ys=range(y,n+j,m) if y>=b else (y,)
        return [(val((s,d,u,v),W),(s,d,u,v)) for u,v in product(xs,ys)]
    out=set()
    for row in rows:
        pieces=sorted([(q,len(increase(t))) for q,t in enumerate(row)],key=lambda z:z[1])
        slots=[list() for _ in range(2)]
        size=[1,1]
        for q,k in reversed(pieces):
            ix=int(size[0]>size[1])
            slots[ix].append(q)
            size[ix]*=k
        def entries(members):
            for vec in product(*(increase(row[k]) for k in members)):
                yield sum(u*(2 if k==0 else 1) for (u,t),k in zip(vec,members))%W,[v for _,v in vec]
        tmp=defaultdict(list)
        for a,vec in entries(slots[0]):tmp[a].append(vec)
        for b,vec in entries(slots[1]):
            for other in tmp.get((1-b)%W,()):
                fullrow=[None]*5
                for q,t in zip(slots[0]+slots[1],other+vec):fullrow[q]=t
                out.add((fullrow[0],*sorted(fullrow[1:])))
    print('lift',n,len(out))
    return out

def repeated():
    m=36
    for a in (2,3):
        rows=filterrows(first(a,m),a,m)
        if a==2:assert not rows
    for n in [72,360,1080,3240]+[3240*3**i for i in range(1,9)]:
        rows=filterrows(lift(rows,m,n),a,n)
        print('period',n,'thresholds',*levels(n)[1:],len(rows))
        m=n
    W,h,k=levels(m)
    assert h>=12 and W%3**12==0
    assert len(rows)==12
    for row in sorted(rows):
        T=(row[0],*row)
        D=[val(t,3**12) for t in T]
        assert sum(D)%3**12==1
        assert all(sum(i*d for i,d in zip(I,D))%3**12
                   for I in product((0,1),repeat=6) if any(I))
        E3=[t for t in T if t[2]==0]
        E5=[t for t in T if t[3]==0]
        assert E3 and E5
        assert len(E3)==1 or len(E5)==1 or E3==[row[0]]*2
        print('representatives',T)
def cost():
    from smallten74 import F,w,c,checks
    R=F(4,16)+F(1,7)+63*w+F(1,3**60)-1
    R-=8*(c(10)+c(50))+3*c(42)+c(56)+c(3**32)+c(875)
    R-=c(4*3**32)+c(500)
    margins={}
    for name,values,overlap,extra in checks(1):
        if name in ('no tens','four extra','q=6, overlap'):
            continue
        if name=='six signs, no ten':values=[60]*6
        if name=='q large, omission':
            values=[10,10*3**32,18]+values[3:]
            extra=0
        if name.startswith('q'):overlap=0
        for s in range(40):
            room=39-2*s-2*(s%2)-len(values)
            need=max(0,(s+3)//4-overlap)
            if room<need:continue
            spent=s*(c(6)+c(18))+2*(s%2)*c(18)
            spent+=sum(map(c,values))+extra
            spent+=need*c(12)+max(0,room-need-3)*c(9)
            if name=='thirty':
                spent+=2*(c(3**16)-c(18))
            assert spent>R,(name,values,s,spent,R)
            margins[name]=min(margins.get(name,1),spent-R)
    for name,gap in sorted(margins.items()):
        print('positive margin',name,gap)
    print('minimum excess',float(min(margins.values())))

def verify():
    repeated()
    cost()
if __name__=='__main__':verify()
