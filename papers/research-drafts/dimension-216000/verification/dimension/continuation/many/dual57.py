"""Exact modular sieve for two exact squares, with unbounded 2- and 3-parts.
A triple (c,x,y) stands for c*2**x*3**y. It records congruence classes
of exponents. Only below the two thresholds are the exponents exact.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd
from unbounded import level, matches, sign, val

PERIODS=(36,72,144,720,1440,4320,12960,38880)
N=PERIODS[-1]


def terms(p,n,c,lo2,lo3,moving=False,abs_h=1):
    L,a,b=level(2,3,n)
    assert L%p==0
    X=range(lo2,n+a) if lo2 else (0,)
    Y=range(lo3,n+b) if lo3 else (0,)
    for x,y in product(X,Y):
        d=c*pow(2,x,L)*pow(3,y,L)%L
        h=(-(1+moving)*d+p//2)%p-p//2
        if abs(h)==abs_h:
            yield (h*d%L,((c,x,y),))


def start_five(r):
    n=PERIODS[0]
    L,a,b=level(2,3,n)
    U=list(terms(5,n,1,2,1))
    D=list(terms(5,n,7,1,1))
    V=list(terms(5,n,7*r,2 if r==1 else 1,0))
    W=list(terms(5,n,7*r,0,1))
    if r==11:
        U+=list(terms(5,n,11,1,1))
        D+=list(terms(5,n,77,1,1))
    return set(matches([U,V,W,U+V+D],L))


def start_seven(u):
    n=PERIODS[0]
    L,a,b=level(2,3,n)
    U=[z for z in terms(7,n,1,2,2) if z[1][0]==u]
    assert len(U)==1
    V=list(terms(7,n,5,2,0))
    W=list(terms(7,n,5,0,2))
    for j in (1,2):
        VE=list(terms(7,n,5,2,0,j==2,3-j))
        WE=list(terms(7,n,5,0,2,j==2,3-j))
        assert not list(matches([U,VE,W],L))
        assert not list(matches([U,V,WE],L))
    others=V+W+list(terms(7,n,1,2,2))+list(terms(7,n,5,1,1))
    # U,V,W and any three extras. Match the last two by their sum.
    table=defaultdict(list)
    for i,(x,(v,)) in enumerate(others):
        for y,(w,) in others[i:]:
            table[(x+y)%L].append((v,w))
    out=set()
    for (x,(v,)),(y,(w,)),(z,(d,)) in product(V,W,others):
        key=(1-U[0][0]-x-y-z)%L
        for j,k in table.get(key,()):
            out.add(tuple(sorted((u,v,w,d,j,k))))
    return out


def lift(p,rows,m,n,marked):
    old,e,f=level(2,3,m)
    L,a,b=level(2,3,n)
    assert L%old==0 and n%m==0 and a>=e and b>=f
    def choices(z,keep):
        c,x,y=z
        X=(x,) if keep or x<e else range(x,n+a,m)
        Y=(y,) if keep or y<f else range(y,n+b,m)
        out=[]
        for i,j in product(X,Y):
            d=c*pow(2,i,L)*pow(3,j,L)%L
            h=sign(p,d)
            assert h
            out.append((h*d%L,((c,i,j),)))
        return out
    out=set()
    for row in rows:
        index=row.index(marked) if marked else -1
        out.update(matches([choices(z,i==index) for i,z in enumerate(row)],L))
    return out


def sieve(p,rows,marked=None):
    m=PERIODS[0]
    counts=[len(rows)]
    for n in PERIODS[1:]:
        rows=lift(p,rows,m,n,marked)
        counts.append(len(rows))
        m=n
    print('p',p,'marked',marked,'matches',*counts)
    return rows


def subset_sums(vals,indices,M):
    for n in range(1,len(indices)+1):
        for s in combinations(indices,n):
            if sum(vals[i] for i in s)%M==1:
                yield s


def consistent(p,row,r=1,marked=None):
    L,a,b=level(2,3,N)
    assert (a,b)==(7,6)
    vals=[c*pow(2,x,L)*pow(3,y,L)%L for c,x,y in row]
    vals=[sign(p,d)*d for d in vals]
    count=Counter(row)
    if p==5:
        assert max(count.values())==1
    m=[count[z] for z in row]
    if marked:
        m[row.index(marked)]=1
    opts={}
    for s,v,idx in ((2,a,1),(3,b,2)):
        mod=s**min(max(z[idx] for z in row),v)
        assert L%mod==0
        opts[s]=list(subset_sums(vals,range(len(row)),mod))
    if p==5:
        for s in ([7] if r==1 else [7,11]):
            assert L%s==0
            opts[s]=list(subset_sums(vals,[i for i,z in enumerate(row) if z[0]%s],s))
    else:
        opts[5]=[(row.index(marked),)]
    if r==11:
        for c,x,y in row:
            if c%11==0:
                continue
            if ((x<a and 2*c*2**x<=55) or (y<b and 2*c*3**y<=55)
                    or (x<a and y<b and 2*2**x*3**y<=55)):
                return set()
    def test(chosen):
        for i,j in combinations(range(len(row)),2):
            c,x,y=row[i]
            d,z,w=row[j]
            if min(x,z)>=a or min(y,w)>=b:
                continue
            g=gcd(c,d)*2**min(x,z)*3**min(y,w)
            J=p
            if (i in chosen[2] and x>=z) or (j in chosen[2] and z>=x):
                J*=2
            if (i in chosen[3] and y>=w) or (j in chosen[3] and w>=y):
                J*=3
            for s in chosen:
                if s>3 and ((i in chosen[s] and d%s) or (j in chosen[s] and c%s)):
                    J*=s
            if J>=2*g*min(m[i],m[j]):
                return False
        return True
    out=set()
    for option in product(*opts.values()):
        chosen=dict(zip(opts,option))
        if test(chosen):
            out.add(tuple(row[i] for i in chosen.get(7,())))
    return out


def five(r):
    rows=sieve(5,start_five(r))
    contacts=defaultdict(list)
    for row in sorted(rows):
        if r==11 and all(c%11==0 for c,x,y in row):
            continue
        for shared in sorted(consistent(5,row,r)):
            print('five',r,row,'shared',shared)
            contacts[shared].append(row)
    return contacts


def seven(u):
    rows=sieve(7,start_seven(u),u)
    result=[z for z in sorted(rows) if consistent(7,z,marked=u)]
    for row in result:
        print('seven',u,row)
    return result


def dyadic_test(row):
    # Check sums omitted from P2. The first odd member must be in P2
    # and every 3-free member must be out. All other memberships free.
    labels=range(6)
    V=tuple(i for i in labels if row[i][2]==0)
    W=tuple(i for i in labels if row[i][1]==0)
    assert 1<=len(V)<=2 and len(W)==1
    rest=[i for i in labels if i not in V+W]
    assert all(row[i][0]==5 and row[i][1]%3==2 for i in V)
    exceptional=[]
    for mask in product((0,1),repeat=len(rest)):
        omitted=V+tuple(i for i,k in zip(rest,mask) if k)
        low=[row[i] for i in omitted if row[i][1]<7]
        high=[row[i] for i in omitted if row[i][1]>=7]
        if low:
            d=[c*2**x*3**y for c,x,y in low]
            s=sum(sign(7,t)*t for t in d)
            if s%128:
                continue
            assert all(y<6 for c,x,y in low)
            assert s and val(abs(s),2)<min([11]+[x for c,x,y in high])
            continue
        if len({x for c,x,y in high})==len(high):
            continue
        assert omitted==V and high==[(5,8,0)]*2
        exceptional.append(row)
    return exceptional


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    print('Periods',*PERIODS)
    r11=five(11)
    u=(1,5,5)
    assert r11=={(u,):[(u,(77,0,1),(77,3,2),(77,5,0))]}
    first=five(1)
    assert sum(map(len,first.values()))==6
    single=sorted(z[0] for z in first if len(z)==1)
    assert single==[(1,2,8),(1,3,3),u]
    for z in first:
        assert len(z)<=2
    assert seven((1,2,8))==[]
    low=seven((1,3,3))
    assert len(low)==2
    assert all(x<7 and y<6 for row in low for c,x,y in row)
    assert all(sum(c*2**x*3**y for c,x,y in row)<3**7 for row in low)
    high=seven(u)
    assert len(high)==7
    exceptional=[x for row in high for x in dyadic_test(row)]
    assert exceptional==[(u,(5,0,7),(5,3,1),(5,4,2),(5,8,0),(5,8,0))]
    print('Remaining dyadic cancellation',exceptional[0])
