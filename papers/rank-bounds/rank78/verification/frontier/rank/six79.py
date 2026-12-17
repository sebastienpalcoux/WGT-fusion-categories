"""Six fours through rank 78. Exact digits are sent as negative entries."""
from fractions import Fraction as F
from mixed6r77 import c,raw,initial,w,H
from sparse76 import few
from fewtwo79 import both
import allpacket77, mix6r79, joint679
from functools import lru_cache

# p,q, packet primes negated at index two, initial minima, final p range.
cases=(
    (5, 7, (), 2, 2, 2, 2),
    (5, 11, (), 1, 1, 2, 3),
    (5, 13, (), 1, 1, 2, 2),
    (7, 11, (), 1, 1, 2, 1),
    (7, 13, (), 1, 1, 2, 1),
    (5, 11, (7,), 2, 1, 2, 3),
    (5, 11, (-7,), 2, 1, 2, 3),
    (5, 7, (11,), 2, 1, 2, 2),
    (11, 7, (5,), 2, 1, 2, 2),
    (5, 13, (7,), 1, 1, 2, 2),
    (5, 13, (-7,), 1, 1, 1, 3),
    (7, 13, (5,), 2, 1, 2, 2),
    (5, 7, (13,), 1, 1, 1, 1),
    (7, 17, (5,), 1, 1, 2, 2),
    (5, 17, (7,), 1, 1, 1, 1),
    (5, 17, (-7,), 1, 1, 1, 2),
    (7, 0, (5, 17), 2, 0, 2, 2),
    (7, 19, (5,), 1, 1, 1, 1),
    (11, 13, (5,), 1, 1, 2, 1),
    (5, 0, (11, 13), 1, 0, 1, 2),
    (11, 17, (5,), 1, 1, 1, 1),
    (11, 0, (7, 13), 1, 0, 1, 1),
    (11, 0, (-7, 13), 1, 0, 1, 1),
    (7, 11, (5, 13), 1, 1, 1, 1),
    (7, 13, (5, 11), 1, 1, 1, 1),
    (7, 0, (5, 11, 13), 2, 0, 2, 2),
    (5, 13, (7, 11), 1, 1, 1, 1),
    (5, 0, (7, 11, 13), 1, 0, 1, 2),
    (5, 11, (-7, 13), 1, 1, 1, 1),
    (5, 13, (-7, 11), 1, 1, 1, 1),
    (5, 0, (-7, 11, 13), 2, 0, 2, 2),
    (5, 0, (-7, -11, 13), 1, 0, 1, 1),
    (11, 0, (5, 7, 13), 2, 0, 2, 2),
    (13, 0, (5, 7, 11), 2, 0, 2, 2),
    (11, 17, (5, 7), 1, 1, 1, 1),
    (5, 0, (-7, 11, 17), 1, 0, 1, 1),
    (7, 0, (5, 11, 17), 1, 0, 1, 1),
    (7, 0, (5, 11, 19), 1, 0, 1, 1),
    (11, 19, (5, 7), 1, 1, 1, 1),
    (11, 19, (5, -7), 1, 1, 1, 1),
    (13, 17, (5, -7), 1, 1, 1, 1),
    (13, 17, (5, 7), 1, 1, 1, 1),
)

def unpack(row):
    p,q,js,m,l,f,A=row
    return p,q,{abs(j):1+int(j<0) for j in js},m,l,f,A


def match(x):
    if x.m!=6 or x.S[:2]!=(2,3) or not x.edges<={6} or x.dense!=1 or x.exact:return
    if x.low[0]<3 or x.low[1]<2:return
    for row in cases:
        p,q,J,m,l,f,A=unpack(row)
        if x.J!=J or x.sparse!=({p,q} if q else {p}):continue
        if x.digit[x.S.index(p)]<m or (q and x.digit[x.S.index(q)]<l):continue
        return row


def exclusion(x):
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    if m!=6:return
    if S==(2,3,5,7,11,23) and J=={5:1,7:2,11:1,23:1}:return 'q23double76'
    if S==(2,3,5,7,13) and J.get(7) and J.get(13):return 'fusion713'
    if S[:4]==(2,3,5,7) and S[4:] in ((11,),(13,)) and J.get(5)==1 and S[-1] in J:return 'fusion57q'
    if len(S)==5 and S[:4]==(2,3,5,7) and J.get(7) in (1,2) and J.get(S[-1])==1:
        if S[-1]==17:return 'fusion717'
        if S[-1] in (19,23):return 'fusion71923'
    if len(S)==4 and {7,11}&J.keys():return 'packet71176'
    if len(S)==4 and len(J)>=2 and sum(S[1:])<=69:return 'twins76'
    if S==(2,3,5,13) and J.get(13)==1:return 'packet1378'
    if S==(2,3,5,7,11,19) and J=={5:1,7:1,11:2,19:1} and x.low[1]>=2:return 'allpacket79'
    if allpacket77.applies(x):return 'allpacket77'
    if S[:2]!=(2,3) or x.low[1]<2 or x.dense!=1:return
    if mix6r79.applies(x):return 'mix6r79'
    if len(S)==4 and S[2]==5 and 10 in E and E<={6,10,15} and x.low[2]>=2:
        if P in ({11},{13}) or (P=={7} and x.digit[3]>=2):return 'four6r79'
    if x.neighbours(7)=={2} and E<={6,14}:
        if S[:4]==(2,3,5,7) and len(S)==5 and S[-1] in (11,13) and J=={5:1} and P=={S[-1]}:return 'mix67r79'
        if S==(2,3,5,7,17) and J=={5:1,17:1}:return 'mix67r79'
        if S==(2,3,5,7,11,13) and J=={5:1,11:1,13:1}:return 'mix67r79'
    if 10 in E and E<={6,10,15} and S[:3]==(2,3,5):
        if S==(2,3,5,11,13) and J=={11:1,13:1}:return 'mix65r79'
        if S[:4]==(2,3,5,7) and len(S)==5 and S[-1] in (11,13) and J=={S[-1]:1} and P=={7}:return 'mix65r79'
        if S==(2,3,5,7,11,13) and J.get(7) in (1,2):
            if P<={11,13} and len(P)<=1 and all(J.get(t)==1 for t in {11,13}-P):return 'mix65r79'
        if S==(2,3,5,7,11,17) and J.get(7) in (1,2) and J.get(11)==J.get(17)==1:return 'mix65r79'
    row=match(x)
    if row and row[-1]<row[-2]:return 'sparsesix79'


def grants(p,q,J,i):
    if (p,i,q,J) in joint679.cases:
        if q:
            yield 112,112,3,3
            for a,b in ((112,2),(3,112)):
                yield a,b,joint679.threshold(p),joint679.threshold(q)
        elif J=={5:1,17:1}:
            yield 112,86,3,0
        elif J=={7:1,11:1,13:1}:
            yield 65,55,3,0
        elif J=={5:1,11:1,17:1}:
            yield 112,97,3,0
        else:
            assert p==11 and set(J)=={7,13}
            yield 112,65,3,0
        return
    for a,b in ((112,2),(3,112)):
        yield a,b,3,3


def smallrows(p,q,J,i):
    if (p,q,J)==(5,7,{}):
        yield 83,23,5,3
    if (p,q,J)==(5,7,{11:1}):
        yield 45,89,3,3
    if (p,q,J)==(7,0,{5:1,17:1}):
        for a,b in ((82,14),(94,38),(106,62)): yield a,b,3,0
    if (p,q,J)==(5,0,{11:1,13:1}):
        for a,b in (((76,37),(96,77)) if i==1 else ((8,18),(28,58),(48,98))):yield a,b,3,0
    if (p,q,J,i)==(5,0,{7:1,11:1,13:1},1):
        yield 65,55,3,0


def split(x):
    row=match(x)
    if not row:return
    p,q,J,m,l,f,A=unpack(row)
    assert f<=A
    r=x.S.index(p)
    t=x.S.index(q) if q else 0
    todo=[]
    for i in range(f,A+1):
        digit=list(x.digit)
        digit[r]=-i
        if q:digit[t]=-l
        def one(a,b,g,h):
            low=list(x.low)
            low[0]=max(a,low[0])
            low[1]=max(b,low[1])
            if (p,q,J,i)==(5,13,{7:2},1):g=max(9,g);h=max(7,h)
            low[r]=max(g,low[r])
            if q:low[t]=max(h,low[t])
            return (*x.row[:x.start],*low,*digit,0)
        for a,b,g,h in grants(p,q,J,i):
            todo.append(one(a,b,g,h))
        for a,b,g,h in smallrows(p,q,J,i):
            if a>=x.low[0] and b>=x.low[1]:todo.append(one(a,b,g,h))
    return tuple(dict.fromkeys(todo))


def parity():
    from math import lcm, prod
    from itertools import product
    for p,q,J,n,b0 in ((7,13,{5:1},2,0),(7,0,{5:1,17:1},2,0),
                        (7,19,{5:1},1,1),(11,0,{7:1,13:1},1,1)):
        L=lcm(p-1,q-1 if q else 1,*(r-1 for r in J))
        K=prod(J)
        total=0
        for g,h,a,b in product(range(1,L,2),range(1,L,2) if q else (0,),range(L),range(L)):
            m=2**a*3**b*K
            P=p**g;Q=q**h
            for s in (1,-1):
                if not any((u*m*Q-s)%p==0 for u in range(1,n+1)):continue
                if q and (m*P-s)%q:continue
                if any((c*m*P*Q//r-s)%r for r,c in J.items()):continue
                total+=1
                assert a%2==0 and b%2==b0
        print('Parity',p,q,J,L,total)
        assert total


def verify():
    if not __debug__:raise RuntimeError('Enable assertions')
    assert 96*60000000**4<2**112
    assert 100776960000*26**16<2**112
    assert 100776960000*448**16<3**112
    assert 12*(300000000//7)**2<2**112
    allpacket77.solve((5,7,11,19),(1,1,2,1),180)
    parity()
    for row in cases:
        p,q,J,m,l,f,A=unpack(row)
        n=1+int(q>0)+sum(h%2 for h in J.values())
        B=initial(J,n)+2*w-2*c(9)
        R=raw(J)+2*w
        D=2*c(42) if J.get(7)==2 else 2*c(110) if J.get(11)==2 else 0
        T=R-D-min(F(11091,10**5)+(n-1)*c(20),F(12653,10**5)+max(1,n-2)*c(20))
        Q=((q-1)*l+1)*c(q*q)if q else 0
        P=((p-1)*m+1)*c(p*p)
        A0=int((B-Q-c(p*p))//((p-1)*c(p*p)))
        assert m<=A0<p
        assert R-H-Q<(p*p-2)*c(p*p)
        if q:
            assert B<P+((q-1)*(l+1)+1)*c(q*q)
            assert R-H-P<(q*q-2)*c(q*q)
        if f!=m:
            assert m==l==1 and f==2
            assert (p,q,J) in ((5,11,{}),(5,13,{}),(7,11,{}),(7,13,{}),
                               (5,13,{7:1}),(7,17,{5:1}),(11,13,{5:1}))
        if l==2:
            assert A0==f==2 and (p,q,J)==(5,7,{})
            low=list(both(5,7,2,2))
            assert low==[(83,23,1,7,2,(2,),3,(2,0))]
        elif f>A0:
            low=[]
        else:
            low=list(few(p,A0,f,q or None,J,high=(112,112)))
            for a,b,s,d,cs,e in low:
                i=sum(cs)
                assert f<=i<=A
                assert (a,b,2*d-1,2*e-1 if q else 0) in set(smallrows(p,q,J,i))
        assert A<=A0 and T<Q+((A+1)*(p-1)+1)*c(p*p)
        print('Sparse',p,q,J,'limits',m,l,A0,f,A,'low',low,flush=True)
    print('Sparse six checks passed.')
if __name__=='__main__':verify()
