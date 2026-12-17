"""Odd valuation two at dyadic valuation four or five.
A term (h,x,y) denotes an unsigned 2**h*q**x*t**y.
All congruences, matches and bounds in this file use exact integers.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd


def val(n,p):
    a=0
    while n%p==0:
        n//=p
        a+=1
    return a


@cache
def level(q,t,n):
    Q=q**n-1
    T=t**n-1
    a=val(T,q)
    b=val(Q,t)
    L=gcd(Q,T)*q**a*t**b
    assert a>=1 and b>=1
    assert pow(q,n+a,L)==pow(q,a,L)
    assert pow(t,n+b,L)==pow(t,b,L)
    return L,a,b


def sign(p,d):
    return int(d%p==p-1)-int(d%p==1)


def degree(v,q,t,L):
    h,x,y=v
    return 2**h*pow(q,x,L)*pow(t,y,L)%L


def matches(groups,L):
    """Each entry in a group is a residue and its tuple of terms."""
    halves=[[],[]]
    sizes=[1,1]
    for group in sorted(groups,key=len,reverse=True):
        side=int(sizes[0]>sizes[1])
        halves[side].append(group)
        sizes[side]*=len(group)
    if sizes[0]>sizes[1]:
        halves.reverse()

    def sums(side):
        for row in product(*side):
            yield sum(x for x,_ in row)%L,tuple(v for _,terms in row for v in terms)

    table=defaultdict(list)
    for x,X in sums(halves[0]):
        table[x].append(X)
    for y,Y in sums(halves[1]):
        for X in table.get((1-y)%L,()):
            yield tuple(sorted(X+Y))


def triples():
    p,q,t,n=7,3,5,36
    L,a,b=level(q,t,n)
    assert (a,b)==(3,1) and L%p==0
    X=range(2,n+a)
    Y=range(1,n+b)
    slots=[list(product([2],X,[0])),list(product([2],[0],Y)),list(product([0],X,Y))]
    for j,i in product((1,2),range(3)):
        groups=[]
        for s,R in enumerate(slots):
            terms=[]
            for v in R:
                d=degree(v,q,t,L)
                k=(-j*d+p//2)%p-p//2
                mult=1+(j==2 and s==i)
                if abs(k)!=(1+((j==1)==(s==i))):continue
                assert mult*k%j==0
                terms.append((d*(mult*k//j)%L,(v,)))
            groups.append(terms)
        assert not list(matches(groups,L))
    print('Three effective degrees at seven, both indices and all positions, no matches.')


def first(p,q,t,n):
    L,a,b=level(q,t,n)
    assert L%p==0
    start=1+(p==7 and q==3)
    def choices(kind,repetitions=1):
        out=[]
        for letter in kind:
            box={
                'U':((2,),range(start,n+a),(0,)),
                'V':((2,),(0,),range(1,n+b)),
                'W':((0,),range(start,n+a),range(1,n+b)),
                'D':((1,2),range(1,n+a),range(1,n+b)),
                'C':((1,2),(1,),range(1,n+b)),
            }[letter]
            for v in product(*box):
                d=degree(v,q,t,L)
                s=sign(p,d)
                if s:
                    out.append((repetitions*s*d%L,(v,)*repetitions))
        return out
    if p==5:
        groups=[choices(k) for k in ['U','V','W','UVD']]
    elif t==17:
        groups=[choices('U',4),choices('V'),choices('W')]
    else:
        assert (p,q,t)==(7,3,5)
        groups=[choices(k) for k in ['U','V','V','W','C','UD']]
    return set(matches(groups,L))


def lift(p,q,t,m,n,rows):
    old,e,f=level(q,t,m)
    L,a,b=level(q,t,n)
    assert n%m==0 and L%old==0 and a>=e and b>=f

    @cache
    def choices(term):
        h,x,y=term
        out=[]
        for u,v in product(range(x,n+a,m) if x>=e else (x,),
                           range(y,n+b,m) if y>=f else (y,)):
            z=h,u,v
            d=degree(z,q,t,L)
            s=sign(p,d)
            assert s
            out.append((s*d%L,(z,)))
        return out

    out=set()
    for row in rows:
        out.update(matches([choices(v) for v in row],L))
    return out


def chain(p,q,t,periods,counts):
    m=periods[0]
    rows=first(p,q,t,m)
    for n,count in zip(periods,counts,strict=True):
        if n!=m:
            rows=lift(p,q,t,m,n,rows)
        print('support',p,q,t,'period',n,'thresholds',*level(q,t,n)[1:],'records',len(rows))
        assert len(rows)==count
        m=n
    return sorted(rows)


def five():
    rows=chain(5,3,7,[36,180,540,1620,4860,14580,102060,714420],[28,1,1,1,1,1,1,1])
    assert rows==[((0,6,2),(1,2,1),(2,0,4),(2,8,0))]
    W,D,V,U=terms=(-35721,-126,9604,26244)
    assert [abs(z) for z in terms]==[2**h*3**x*7**y for h,x,y in rows[0]]
    assert all(z%5==4 for z in terms)
    for m in [4,3**7,7**3]:
        masks=[mask for mask in product((0,1),repeat=4)
               if sum(z*i for z,i in zip(terms,mask))%m==1]
        print('At five, modulus',m,'allowed subsets',masks)
        assert masks and all(k[0] and k[1] for k in masks)
    assert 2*gcd(W,D)<2*3*5*7


def seven():
    for q in (3,5):
        assert not chain(7,q,17,[48],[0])
    assert all((4*pow(13,b,7))%7 not in (1,6) for b in (0,1))
    assert (4*5)%9==2 and (-5**3)%9==1
    rows=chain(7,3,5,[36,180,360],[4676,102,4])
    for row in rows:
        tlist=[v for v in row if v[2]==0]
        assert tlist and len(set(tlist))==len(tlist)
        assert all(h==2 and x>=2 for h,x,y in tlist)
        assert any(y>=2 for h,x,y in row)
        assert all(x==0 or y!=1 for h,x,y in row)
        assert all(h==2 for h,x,y in row if y==1)
        vals=[sign(7,degree(z,3,5,175))*degree(z,3,5,175)%25 for z in tlist]
        print('At seven, row',row,'remaining residues modulo 25',vals)
        assert all(sum(subset)%25!=1 for k in range(1,len(vals)+1)
                   for subset in combinations(vals,k))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    triples()
    seven()
    five()
