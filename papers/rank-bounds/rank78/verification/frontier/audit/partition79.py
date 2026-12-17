"""Check direct theorem hypotheses and reconstruct every refinement from decoded tables.

From verification/frontier/audit, run python3 partition79.py ../rank . [output.tsv].
No call to the profile partition or its search driver is used.
"""
import csv,sys
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product
assert __debug__ and len(sys.argv) in (3,4)
root,folder=map(Path,sys.argv[1:3])
sys.path.insert(0,str(root.resolve()))
import release,six79,allpacket77

def read(name):
    with (folder/(name+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def vec(s):
    return tuple(map(int,s.split(','))) if s!='-' else ()
profiles=read('profiles')
jobs=read('recursive')
assert len(profiles)==4196
by_parent=defaultdict(list)
for job in jobs:
    p=int(job['preliminary'])
    assert p in range(len(profiles))
    by_parent[p].append(job)
direct=Counter()
changes=Counter()
counts=Counter()
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from itertools import combinations_with_replacement
import powers78,means78
def cost(b):return F(1,64)-F(1,b*b)

import large479,double479,joint679
def possible_digit(p,digits,A=None,B=None):
    """Maximize an integer digit budget at a selected four-fours prime."""
    assert m==4 and k>=5 and E<={6} and p in P
    allowance=F(1,10**8)+F(1,4)+F(73,64)-1-3*cost(20)
    allowance-=sum(j*(F(q,64)-F(1,q)) for q,j in c.items())
    if (A or a)>=17 or (B or b)>=11 or c=={5:1,7:2} and P=={11,13} or c=={5:1} and P=={7,17}:
        allowance-=F(1,64)-F(2,729**2)
    elif E:allowance-=2*cost(12)
    for q in P-{p}:
        allowance-=((q-1)*digits[S.index(q)]+1)*cost(q*q)
    high=cost(p**3) if allowance<(p*p-2)*cost(p*p) else cost(p*p)
    return max([0]+[v for v in range(1,p)
                 if p*cost(p*p)+(v-1)*(p-1)*high<=allowance])

def matching6():
    if A or dense!=1 or m!=6 or exact or a<3 or b<2:return
    for p,q,labels,L,N,I,T in six79.cases:
        indices={abs(z):2 if z<0 else 1 for z in labels}
        if P!={p,q}-{0} or c!=indices:continue
        if L<=h[S.index(p)] and (not q or N<=h[S.index(q)]):
            return p,q,N,I,T

def covered():
    if theorem=='three79':return k==3 and all(e%2==0 and e//2 in S for e in E)
    if theorem=='joined713none':return S==(2,3,7,13) and set(c)=={7,13}
    if theorem=='quadpair79':return m==4 and S in ((2,5,7,11),(2,5,7,13)) and E=={10} and c=={7:1,S[3]:1}
    if theorem=='eights79':return m==8
    if theorem=='three5':return k>=4 and m==3 and a>=4
    if theorem=='joined77none':return S==(2,3,7,11) and set(c)=={7,11}
    if theorem=='packet71176':return m==6 and k==4 and set(c)&{7,11}
    if theorem=='twins76':return m==6 and k==4 and len(c)>=2 and sum(S[1:])<=69
    if S[:2]!=(2,3):return False
    assert min(a,b)>=2
    if theorem=='projection379':
        assert m==3 and k>=5 and not A and dense==1 and len(P)==1 and min(a,b)>=2
        p,=P
        L,T={
           (5,((7,1),(11,1))):(4,9),
           (5,((7,1),(13,1))):(3,9),
           (7,((5,1),(11,1),(13,1))):(2,9),
           (11,((5,1),(7,1))):(3,7),
           (13,((5,1),(11,1))):(1,7),
           (17,((5,1),(7,1),(11,1))):(1,5),
           (17,((5,1),(7,2),(11,1))):(1,5)
        }[p,tuple(sorted(c.items()))]
        allowance=F(1,10**8)+F(3,16)+F(74,64)-1+sum(z*(F(1,q)-F(q,64)) for q,z in c.items())
        assert allowance<(p*p-2)*cost(p*p)
        assert all(t*p*cost(p*p)+(L+1-t)*(p-1)*cost(p**3)>allowance for t in range(1,L+2))
        assert (p,prod(c),T) in powers78.cases+((7,55,9),(13,55,7),(11,455,7))
        return all(i>3 for i,*_ in finite(tuple(sorted(c.items())),((p,1,L,T),)))
    if theorem=='qmom77':
        return H[:2]==(5,7) and k==5 and set(c)==set(H) and (
            H[2]==13 or (H[2] in (17,19) and set(c.values())=={1}))
    if theorem=='midmom77':return H==(5,11,13) and c=={5:1,11:1,13:1}
    if theorem=='four78':return H==(5,7,11,13) and c=={5:1,7:1,11:1,13:1}
    if theorem=='eleven78':return H==(5,7,11) and c=={5:1,7:1,11:2}
    if theorem=='threeq78':return k==5 and c in ({5:1,11:1,13:2},{5:1,11:1,19:1},{5:1,13:1,17:1})
    if theorem=='double71377':
        return H==(5,7,13) and c=={5:1,7:2} and P=={13} or (
            H==(5,7,11,13) and c=={5:1,7:2,11:1} and P=={13} and m<=2)
    if theorem=='h7q78':
        return H==(5,7,11,17) and c=={5:1,7:2,11:1,17:1} or (
              P=={11} and (H==(5,7,11) and c=={5:1,7:2} or
              H==(5,7,11,13) and c=={5:1,7:2,13:1}))
    if theorem=='mixtriple77':
        return H[:2]==(5,7) and H[2:] in ((11,),(13,),(17,),(11,13)) and j==2 and set(H[2:])<=set(c)

    if theorem=='fourend79':return H==(5,7,11,13) and c=={5:1,7:1,11:1,13:2}
    if theorem=='mix2379':return H==(5,7,11,23) and j==2 and c.get(11)==c.get(23)==1
    if theorem=='low79':
        return m in (1,2) and H in ((5,7,17),(5,7,19)) and P=={H[-1]} and c=={5:1,7:j} and j in (1,2)
    if theorem=='smallm79':
        return H==(5,7) and P=={5} and c=={7:1} and m<=3 and (
              m==3 or h[2]>m+1 or exact and min(a,b)<=8)
    if theorem=='single79':return H==(5,7,13) and m<=2 and E=={6} and P=={13} and c=={5:1,7:1}
    if theorem=='mix1979':return H==(5,7,19) and j==2 and c.get(19)==1
    if theorem=='mix4low79':return m<=3 and H==(5,7) and c=={7:1} and 10 in E
    if theorem=='mix4s79':return m==3 and 10 in E and (
          H==(5,7) and P=={7} and min(lo[2:])>=2 and lo[3]>=3 or H==(5,11) and c=={11:1})
    if theorem=='mix72579':return H==(5,7) and m==2 and c=={5:1} and A=={14} and lo[3]>=2
    if theorem=='mixmore79':return m==4 and A=={10} and H in ((5,7,17),(5,7,11,13)) and c=={p:1 for p in H[1:]}
    if H in ((5,7,11),(5,7,13)):
        q=H[-1]
        if theorem=='mixsmall79':return m in (1,2) and A=={10} and c=={7:1,q:1}
        if m in (3,4):
            if theorem=='mix71179':return A=={10} and (c=={7:1,q:1} or q==11 and c=={7:1,q:2})
            if theorem=='mixsparse79':return A=={10} and (q in P and j in (1,2) or m==4 and q==11 and P=={7} and c=={11:1})
            if theorem=='mixboth79':return A=={10,15} and (c=={7:1,q:1} or q==11 and P=={11} and j==2)
            if theorem=='mixseven79':
                return A=={14} and c.get(5)==1 and (
                    c.get(q)==1 and (m==4 or q==11 and 6 in E)
                    or m==4 and q==11 and 6 in E and (q in P or c.get(q)==2))
    if m==4:
        if theorem=='iso77':return H in ((5,11),(5,13)) and a>2 and len(P)==len(c)==1 and set(c.values())=={1}
        if theorem=='quad79mixed':return H==(5,7) and (A=={30} and j==1 or 14 in A and c=={5:1})
        if theorem=='quad79five':return 10 in E and (
             H==(5,7) and P=={7} or H in ((5,11),(5,13)) and c=={H[-1]:1})
        if theorem=='quad79mix':return H==(5,7) and j==1 and 10 in E
        if theorem=='quad579':return H==(5,7) and j==1 and P=={5} and b>=11
        if theorem=='dense579':return H==(5,7) and j==1 and E=={6} and dense==5 and lo[2]>=2
        if theorem=='sign7q78':return H==(7,11,13) and c=={7:1,11:1,13:1}
        if theorem=='five1117':return H==(5,11,17) and c=={5:1,11:1,17:1}
        if theorem=='digit479':return not A and any(h[S.index(p)]>possible_digit(p,h) for p in P)
        if theorem=='single479':return not A and (
             H==(5,11,13) and c=={5:1,11:1} and P=={13} and possible_digit(13,h)==1 or
             H==(5,7,11,17) and c=={5:1,7:2,11:1} and P=={17} and possible_digit(17,h)==1)
        if theorem=='power478':return H==(5,7,13,17) and not A and c=={5:1,7:2,13:1} and P=={17} and possible_digit(17,h)==1

        if theorem=='signedproject479':
            if A or len(P)!=1 or not j==1 or len(c)!=2:return False
            p,=P
            q,=set(c)-{7}
            e={(11,1,5):65,(11,2,5):59,(13,1,5):63,(5,1,11):35}[q,c[q],p]
            D=possible_digit(p,h)
            assert D<=(3 if q==13 else 4)
            t=next(m for z,L,m in powers78.cases+large479.cases if z==p and L==prod(c))
            rows=finite(tuple(sorted(c.items())),((p,h[S.index(p)],D,t),))
            return all(u>=6 and 2**u*3**v*prod(c)*p**g>=2**e for u,v,g in rows|{(40,26,lo[S.index(p)])}
                       if u>=a and v>=b and g>=lo[S.index(p)])
    if m==6:
        if theorem=='allpacket77':return any(H==L and c==dict(zip(L,J)) for L,J,n in allpacket77.cases())
        if theorem=='fusion713':return H==(5,7,13) and 7 in c and 13 in c
        if theorem=='fusion717':return H==(5,7,17) and j in (1,2) and c.get(17)==1
        if theorem=='fusion71923':return H in ((5,7,19),(5,7,23)) and j in (1,2) and c.get(H[2])==1
        if theorem=='fusion57q':return H in ((5,7,11),(5,7,13)) and c.get(5)==1 and H[2] in c
        if theorem=='q23double76':return H==(5,7,11,23) and c=={5:1,7:2,11:1,23:1}
        if theorem=='packet1378':return H==(5,13) and c.get(13)==1

        if theorem=='allpacket79':return H==(5,7,11,19) and c=={5:1,7:1,11:2,19:1}
        if theorem=='sparsesix79':
            z=matching6()
            return z and z[3]>z[4]
        if dense!=1:return False
        if theorem=='mix67r79':
            return A=={14} and (
             H in ((5,7,11),(5,7,13)) and c=={5:1} and P=={H[2]} or
             H in ((5,7,17),(5,7,11,13)) and c=={q:1 for q in H if q!=7})
        if 10 not in A or A-{10,15}:return False
        if theorem=='four6r79':
            return k==4 and H[0]==5 and lo[2]>=2 and (P in ({11},{13}) or P=={7} and h[3]>=2)
        if theorem=='mix6r79':
            return H[:2]==(5,7) and len(H)==3 and H[-1] in (11,13,17,19) and P=={H[-1]} and c in ({7:1},{7:2})
        if theorem=='mix65r79':
            return (H in ((5,7,11),(5,7,13)) and P=={7} and c=={H[-1]:1}
                 or H==(5,11,13) and c=={11:1,13:1}
                 or H==(5,7,11,13) and j in (1,2) and P<={11,13} and len(P)<=1
                       and all(c[q]==1 for q in {11,13}-P)
                 or H==(5,7,11,17) and j in (1,2) and c.get(11)==c.get(17)==1)
    return False

@lru_cache(None)
def finite(J,Q):
    """Exact residuals below either 40 or 26 by direct CRT multiplication."""
    primes=dict(J)
    out=set()
    for powers in product(*(range(3,n,2) for p,f,t,n in Q)):
        U=[p**v for (p,*_),v in zip(Q,powers)]
        W=prod(U)*prod(primes)
        # One small exponent bounds the other via the packet powers lemma.
        upper=max(40,min(((W*j*max(2**39,3**25))**((p-1)//j-1)).bit_length() for p,j in J))
        options=[]
        for (p,f,t,n),gamma in zip(Q,powers):
            ds=[p**i for i in range(0,gamma-2,2)]
            options.append({1+sum(row) for h in range(f,t+1)
                            for row in combinations_with_replacement(ds,h-1)})
        targets=set()
        for C in product(*options):
            D=sum((W//p)*j for p,j in J)+sum((W//u)*d for u,d in zip(U,C))
            for eps in (1,-1):
                targets.add((eps*pow(D,-1,W))%W)
        for q,r,limit in ((2,3,40),(3,2,26)):
            hits=defaultdict(list)
            z=r*r
            for i in range(2,upper):
                hits[z].append(i)
                z=z*r%W
            z=pow(q,-1,W)
            for t in targets:
                value=t*z%W
                for i in range(2,limit):
                    value=value*z%W
                    for l in hits.get(value,()):
                        a0,b0=(i,l) if q==2 else (l,i)
                        M=W*2**a0*3**b0
                        if all((j*M//p//X)**((p-1)//j-1)>X*p**((p-1)//j-1)
                               for p,j in J for X in (2**a0,3**b0,*U)):
                            out.add((a0,b0,*powers))
    return out

def barrier(p):
    return next(2*t-1 for t in range(2,33) if p**t>300000000)

def refined():
    assert not exact and E<={6} and dense==1
    def child(u=2,v=2,dig=None,**kwargs):
        return (tuple(max(t, (u,v)[i] if i<2 else kwargs.get('more',{}).get(S[i],1))
                      for i,t in enumerate(lo)),dig or h,0)
    def both(U,V):
        return [(a,b)] if (a>=U or b>=V) else [(U,b),(a,V)]
    packet=tuple(sorted(c.items()))
    if S==(2,3,5,7) and m==4 and not c:
        assert E=={6} and P=={5,7} and lo==(2,2,3,3) and h==(1,1,1,1)
        return 'quaddual79',[(lo,h,0),*(child(i,j,(1,1,D,F)) for (D,F),(i,j) in
               product(((1,2),(2,1),(2,2),(3,1)),((44,2),(2,80))))]
    if S==(2,3,5,7) and c=={7:1} and m<=3:
        assert P=={5} and m<=2
        ranges={1:[(38,9,3)],2:[(51,9,3),(9,15,3)],3:[(120,22,5)]}
        return 'smallm79',[((*vals,1),(1,1,d,1),0) for d in range(max(1 if m==0 else 2,h[2]),m+2)
                                 for vals in ranges[d]]
    if m<=3:
        if m==2 and H==(5,7,13) and c=={5:1,13:1} and P=={7} and E=={6}:
            return 'low71379',[child(118,26)]
        assert m<=2 and H[0]==5 and len(P)==1 and max(c.values())<=2 and min(a,b)>=2
        assert prod(H) in (385,455,715,5005) and any(q<=7 and t==1 for q,t in packet)
        p,=P
        D=F(1,10**8)+F(m,16)+F(77-m,64)-1-sum(t*(F(q,64)-F(1,q)) for q,t in packet)
        A0=int((D//cost(p*p)-1)//(p-1))
        assert h[S.index(p)]<=A0<=4 and D<(p*p-2)*cost(p*p)
        T=next(t for q,K,t in powers78.cases+((7,55,9),(13,55,7),(11,455,7)) if q==p and K==prod(c))
        out=[child(40,26)]
        for i,l,g in finite(packet,((p,h[S.index(p)],A0,T),)):
            if i>=a and l>=b and g>=lo[S.index(p)]:
                out.append(((i,l,*(g if z==p else 1 for z in H)),h,1))
        return 'project79',out
    if m==6:
        p,q,N,I,T=matching6()
        assert T>=I
        out=[]
        for d in range(I,T+1):
            digit=tuple(-d if z==p else -N if z==q else v for z,v in zip(S,h))
            E1={(112,2,3,3),(3,112,3,3)}
            if (p,d,q,c) in joint679.cases:
                if q:
                    E1={(112,112,3,3),(112,2,barrier(p),barrier(q)),(3,112,barrier(p),barrier(q))}
                else:
                    U,V={(5,17):(112,86),(7,11,13):(65,55),(5,11,17):(112,97),(7,13):(112,65)}[tuple(sorted(c))]
                    E1={(U,V,3,0)}
            L=[]
            if (p,q,c)==(5,7,{}):L=[(83,23,5,3)]
            if (p,q,c)==(5,7,{11:1}):L=[(45,89,3,3)]
            if (p,q,c)==(7,0,{5:1,17:1}):L=[(82+12*i,14+24*i,3,0) for i in range(3)]
            if (p,q,c)==(5,0,{11:1,13:1}):
                L=[(76,37,3,0),(96,77,3,0)] if d==1 else [(8+20*i,18+40*i,3,0) for i in range(3)]
            if (p,q,c,d)==(5,0,{7:1,11:1,13:1},1):L=[(65,55,3,0)]
            E1.update(t for t in L if t[0]>=a and t[1]>=b)
            for i,l,g,r in E1:
                if (p,q,c,d)==(5,13,{7:2},1):g=max(g,9);r=max(r,7)
                out.append(child(i,l,digit,more={p:g,q:r}))
        return 'sparsesix79',out
    assert m==4 and k>=5
    cuts=((5,11,{7:2},2,3,120,120),(5,13,{7:1},1,2,120,120),
             (13,0,{5:1,7:1},2,2,120,120),(7,17,{5:1},1,1,120,120),*release.CUTS)
    tails=[(a,b)]
    split=None
    if c=={5:1} and P=={7,13}:split=7
    if E:
        if c=={7:1,13:1} and P=={5}:split=5
        if c in ({5:1,17:1},{5:1,11:1,13:1}) and P=={7}:split=7
    for p,q,J,f,D,U,V in cuts:
        if c==J and P=={p,q}-{0} and h[S.index(p)]>=f:
            if possible_digit(p,h)<=D and (not q or possible_digit(q,h)<=1):
                tails=both(U,V)
                break
    digits=[h]
    if split:
        i=S.index(split)
        if h[i]==1:digits.append((*h[:i],2,*h[i+1:]))
    out=[]
    for (u,v),d in product(tails,digits):
        if not c:
            out.append(child(u,v,d))
            continue
        if P in ({7,13},{11,13}) and c in ({5:1},{5:1,7:1},{5:1,7:2}) and (7 not in P or d[3]==1):
            out.extend((child(max(u,60),max(v,38),d),
                        child(u,v,d,more={x:barrier(x) for x in P})))
            continue
        if any(c==J and P=={p,q} and possible_digit(p,d,u,v)<=C and possible_digit(q,d,u,v)<=1
               for J,p,q,C in double479.cases):
            out.extend((child(max(u,60),max(v,38),d),
                        child(u,v,d,more={x:barrier(x) for x in P})))
            continue
        Q=()
        if len(P)==1 and max(c.values())<=2:
            p=next(iter(P))
            f=d[S.index(p)]
            D=1 if f==1 and split==p else possible_digit(p,d,u,v)
            for z,K,N in powers78.cases+large479.cases:
                if z==p and prod(c)==K and 1<=D<=(3 if K==91 else 4):
                    Q=((p,f,D,N),)
                    break
        if not Q:
            out.append(child(u,v,d))
            continue
        out.append(child(max(u,40),max(v,26),d))
        for i,z,*g in finite(packet,Q):
            if i<u or z<v:continue
            sparse={p:e for (p,*_),e in zip(Q,g)}
            if any(e<lo[S.index(p)] for p,e in sparse.items()):continue
            if any(P=={p} and c=={q:1,r:1} and g==[3] and (i,z) in solutions
                   for p,q,r,solutions in means78.cases):continue
            out.append(((i,z,*(sparse.get(p,1) for p in H)),d,1))
    return 'four-sparse',out

changed_rows=[]
references={
  'quaddual79':'sq:dual79',
  'smallm79':'sq:smallm79',
  'low71379':'sq:low71379',
  'project79':'sq:low79,sq:project78,sq:egyptexponent79',
  'four-sparse':'sq:digit479,sq:project78,sq:double479,sq:egyptexponent79',
  'sparsesix79':'sq:sparsesix79,sq:joint679',
}
for n,u in enumerate(profiles):
    assert int(u['id'])==n
    S=vec(u['S'])
    H=S[2:]
    k,m=len(S),int(u['m'])
    E=set(vec(u['edge_products']))
    A=E-{6}
    dense=int(u['dense_product'])
    c={p:j for p,j in zip(S,vec(u['j'])) if j}
    j=c.get(7,0)
    P={p for p in S if p>3 and p not in c and all(x%p for x in (dense,*E))}
    lo,h=map(vec,(u['exponents'],u['digits']))
    a,b=lo[:2]
    exact=int(u['exact_flag'])
    if u['exclusion']!='recursion':
        theorem=u['exclusion'].removeprefix('sq:')
        assert covered() and n not in by_parent,(n,theorem)
        direct[theorem]+=1
        continue
    children=by_parent[n]
    assert children and all(int(v['children'])==len(children) for v in children)
    actual=sorted((vec(v['exponents']),vec(v['digits']),int(v['exact_flag'])) for v in children)
    if actual==[(lo,h,exact)]:
        assert children[0]['refined']=='0'
    else:
        theorem,expected=refined()
        assert actual==sorted(set(expected)),(n,actual,expected)
        counts[len(children)]+=1
        changes[theorem]+=1
        changed_rows.append((n,m,u['S'],u['j'],u['digits'],u['exponents'],
                             theorem,references[theorem],len(children),
                             ','.join(v['job'] for v in children)))
if len(sys.argv)==4:
    with Path(sys.argv[3]).open('x') as dest:
        tsv=csv.writer(dest,delimiter='\t',lineterminator='\n')
        tsv.writerow(('parent','m','support','packet_indices','initial_digits','initial_exponents',
                      'family','references_for_family','child_count','jobs'))
        tsv.writerows(changed_rows)
print('Direct rows',sum(direct.values()),len(direct),'theorems')
for name,total in sorted(direct.items()):print(name,total)
print('Recursion',len(by_parent),'parents',len(jobs),'assignments',len({int(v['job']) for v in jobs}),'jobs')
print('Changed ranges',sorted(changes.items()),'children per modified profile',sorted(counts.items()))
print('Every listed profile matches a theorem or a covering family of children.')
