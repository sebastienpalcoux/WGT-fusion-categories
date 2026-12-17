"""Complete classification of possible minimal divisors up to the first frontier.
No estimate of counts is used to terminate enumeration.
Python 3.10+ without -O. All predicates refer to labels in Dimension.tex.
"""
from base import F,R
from manyrules import classify
from collections import Counter,defaultdict
from itertools import combinations,product
from math import prod,isqrt
import sys, gzip
D=216000**2-1
F0=176400**2
def valuation(a,p):
    u=0
    while a%p==0:
        u+=1
        a//=p
    return u
def squarefull():
    # M=m² L, L square-free dividing rad(m).
    for m in range(1,R+1):
        p=[u for u,b in F[m]]
        powers=[2*valuation(b,u) for u,b in F[m]]
        base=m*m
        for bits in product((0,1),repeat=len(p)):
            z=base
            for t,b in zip(p,bits):
                if b:
                    z*=t
                    if z>D:break
            if z<=D:
                yield z,{t:h+b for t,h,b in zip(p,powers,bits)}
def tail(E):
    # Direct cloud:attach. A previous exclusion of A gives *all* powers
    # of any one fresh odd prime p>U(A)+1. No dependence on p.
    t=0
    if len(E)<2:return 0
    for k in range(2,len(E)+1):
        for S in combinations(E,k):
            if k==2:
                u=min(i**(E[i]-1)-i for i in S if i!=2)
            else:
                H=prod(i**(E[i]//2) for i in S)
                u=min((i**E[i]-1)*(H//(i**(E[i]//2)*max(j**(E[j]//2) for j in S if j!=i))) for i in S if i!=2)
            t=max(t,u)
    return t
def three(E,pos,old):
    n=prod(t**h for t,h in E.items())
    x,y,z=E
    a,b,c=E[x],E[y],E[z]
    if min(E.values())<=4:return 'prop:three-four'
    if E.get(3)==5:return 'prop:three-three-five'
    if x==2:
        if a-pos==4:return 'prop:three-four'
        if a-pos==5:return 'prop:three-two-five'
        if a in (6,7):
            if not pos:return 'prop:three-two-six'
            assert a==7 and (y>3 or z>5 or min(b,c)<=11)
            return 'prop:positive-six' if old else 'three-family:positive-six'
    if any(E[p]==5 and (p in (5,7) or x>2 and (p<2*q or p%4==3 and p*p<6*q*q)) for p,q in ((x,y),(y,x))):
        return 'new:oddcompanion'
    assert x==2 and y==3
    if z>7 and a in (8,9):return 'later:larger'
    if not old:
        if z==7 and c==5:return 'new:three-seven'
        if z==5 and c==5 and a<=25+pos:return 'new:quintic-five'
        if z==5 and a in (8,9) and b in (6,7) and not pos:return 'f15:ordinary'
    if c==5 and ((z==5 and (a<=11 and b<=11 or a<=13 and b<=9 or a<=17 and b<=7)) or (z==7 and a<=13 and b<=9)):
        return 'prop:three-quintic'
    if z==7:
        if a==9:
            assert n==2*148176**2
            return "seven:twice-end"
        assert a==8 and (pos or not any((16*y**j)%z in (1,z-1) for j in range(2,b//2+1)))
        return 'new:sixteen'
    assert z==5 and n%(54000**2)==0
    m=n//(54000**2)
    ordinary={1:'core:allten+red:fortyeight+core:finishthree',3:'next:eight',4:'next:exclude-forty',8:'eleven:end',9:'nine:ordinary-end',10:'ten:excluded'}
    ordinary[2]=ordinary[5]=ordinary[1]
    ordinary[6]=ordinary[3]
    positive={1:'prop:positive-seven',2:'dim:posten+core:finishthree',4:'next:pos9excluded',6:'new:positive-done',8:'p10:end',9:'nine:positive-end',10:'ten:excluded'}
    positive[3]=positive[5]=positive[1]
    if m==15:
        if pos:return 'prop:positive-seven'
        return 'OPEN-fifteen' if old else 'f15:ordinary'
    if m==12:
        if pos:return 'twelve:positive'
        return 'OPEN-uniform' if old else 'twelve:ordinary-end'
    return (positive if pos else ordinary)[m]
def exclude(M,E,pos=False,old=False):
    k=len(E)
    assert M<=D
    if k<3:return 'red:arithmetic'
    if pos and E.get(2,0)<3:return 'red:small2+red:arithmetic'
    a=E.get(2,0)-pos
    if a==2 or (a==3 and k<=5):return 'red:four2'
    if not old and a==3:return 'fam:dyadic-three'
    if k==3:return three(E,pos,old)
    odd={p:e for p,e in E.items() if p>2}
    sq=[p for p,e in odd.items() if e==2]
    if sq:
        if not old:
            if 3 in sq:return 'red:cost'
            if 2 not in E:
                if any(p in (3,5,7,13,17) for p in sq):return 'fam:odd-square'
                if 11 in sq and k==4 and (len(sq)>1 or any(E.get(t,100)>0 and E.get(t,100)<=j for t,j in ((3,9),(5,7),(7,5),(19,3)))):return 'fam:odd-eleven'
            if k in (4,5) and list(odd.values()).count(3)>=k-3:return 'fam:square-cubes'
            if k==4 and 2 in E and a<=5:return 'fam:twounbounded'
            if k==4 and 2 in E:
                for p in sq:
                    for q,b in odd.items():
                        if q==p:continue
                        if a<=5 and b<=25 or a<=9 and q==3 and b<=7 or a<=7 and q==7 and b<=5:
                            return 'fam:project'
            for p in sq:
                powers=sorted((t**((h-(t==2 and pos))//2) for t,h in E.items() if t!=p))
                if 2*prod(powers[:-2])<=p:return 'red:gcd'
            rule=classify(E,pos)
            assert rule, (M,E,pos)
            return rule
        return 'red:no4sq'
    if k>=5:
        if not old and not pos and k==5 and a==4 and list(odd.values()).count(3)>=3:return 'fam:four-of-eight'
        return 'new:fiveall'
    if 3 in odd.values():
        if not old:
            if list(odd.values()).count(3)>=2:return 'red:no4cube.multiple'
            if a==4 or a==5 and not pos:return 'red:no4cube.dyadic'
            if 4 in odd.values():return 'red:no4cube+new:paircondition'
            if odd.get(3)==5:return 'red:no4cube+prop:three-three-five'
        return 'red:no4cube'
    if not old and a in (4,5) and 3 in E and all(e in (4,5) for e in odd.values()):return 'fam:replace'
    if not old and a in (4,5) and any(c%prod(t**(h//2) for t,h in odd.items())==0 for c in (33075,55125,27225,38025,65025,53361,74529)):return 'fam:dyadic-caps'
    if a==4:return 'red:no4four'
    if a==5 and not pos:
        assert 4 in odd.values()
        return 'red:no4five'
    assert set(E)=={2,3,5,7} and M%(88200**2)==0
    j=M//(88200**2)
    if pos:return {5:'four:positive',1:'four:positive',2:'p6:positive',3:'four:positive',4:'p7:exclude'}[j]
    if j==5:return "OPEN-five" if old else "f5:closed"
    if j==4:return 'OPEN-real' if old else 'cloud:four-end'
    if j==3:return 'ot:exclude'
    assert j in (1,2)
    return 'four:jointlow+four:no12+new:exclude36'

def ledger(write=False):
    K=Counter()
    labels=Counter()
    oldlabels=Counter()
    changed=Counter()
    frontier=Counter()
    unresolved=[]
    allcores=set()
    maxtail=0
    out=None
    if write:
        out=gzip.GzipFile('ledger.tsv.gz','wb',mtime=0)
        out.write(b'M\tprime_factors\told_ordinary\told_positive\tordinary\tpositive\tU\n')
    for M,E in squarefull():
        assert M not in allcores
        allcores.add(M)
        K[len(E)]+=1
        old=[exclude(M,E,pos,True) for pos in (False,True)]
        current=[exclude(M,E,pos) for pos in (False,True)]
        for pos,rule in enumerate(current):
            labels[rule]+=1
            oldlabels[old[pos]]+=1
            if old[pos].startswith('OPEN-'):unresolved.append((M,pos))
            if old[pos]!=rule:changed[(old[pos],rule)]+=1
            if F0%M==0:frontier[(pos,rule)]+=1
        u=tail(E)
        maxtail=max(maxtail,u)
        if out is not None:
            factors=' '.join('%d^%d'%(p,v) for p,v in E.items()) or '1'
            out.write(('\t'.join(map(str,(M,factors,*old,*current,u)))+'\n').encode())
    if out:out.close()
    assert sorted(unresolved)==[(F0,0),(12*54000**2,0),(5*88200**2,0),(15*54000**2,0)]
    assert set(x for x in allcores if F0%x==0)=={2**a*3**b*5**c*7**d for a in (0,2,3,4,5,6,7,8) for b,c,d in product((0,2,3,4),repeat=3)}
    assert labels['red:no4sq']==0
    assert sum(x for (old,new),x in changed.items() if old=='red:no4sq')==oldlabels['red:no4sq']
    assert set(x for x in allcores if (D+1)%x==0)=={2**a*3**b*5**c for a in (0,*range(2,13)) for b,c in product((0,2,3,4,5,6),repeat=2)}-{D+1}
    print('Square-full integers',len(allcores),'up to',D)
    print('By support',sorted(K.items()))
    print('Earlier open at or below cutoff',unresolved)
    print('Max U',maxtail,'four-prime U',tail({2:8,3:4,5:4,7:4}),'three-prime U',tail({2:10,3:7,5:6}))
    print('Counts of primary rules. Each M has two entries, including impossible table types.')
    for key in sorted(set(labels)|set(oldlabels)):print(key,oldlabels[key],labels[key])
    print('Frontier divisors by type')
    for key,l in sorted(frontier.items()):print(*key,l)
    print('Changed rules')
    for key,l in sorted(changed.items()):print(*key,l)
if __name__=='__main__':
    assert __debug__
    ledger('--write' in sys.argv)

