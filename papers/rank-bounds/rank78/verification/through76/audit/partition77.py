"""Check direct theorem hypotheses and reconstruct every refinement from decoded tables.

Run as python3 partition77.py verification/rank verification/audit.
No call to the profile partition or its search driver is used.
"""
import csv,sys
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product
assert __debug__ and len(sys.argv)==3
root,folder=map(Path,sys.argv[1:])
sys.path.insert(0,str(root.resolve()))
import release,six77,allpacket77

def read(name):
    with (folder/(name+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def vec(s):
    return tuple(map(int,s.split(','))) if s!='-' else ()
profiles=read('profiles')
jobs=read('recursive')
assert len(profiles)==2956
by_parent=defaultdict(list)
for job in jobs:
    p=int(job['preliminary'])
    assert p in range(len(profiles))
    by_parent[p].append(job)
direct=Counter()
changes=Counter()
counts=Counter()
def covered():
    if theorem=='eights77':return m==8
    if theorem=='three5':return k>=4 and m==3 and a>=4
    if theorem=='joined77none':return S==(2,3,7,11) and set(c)=={7,11}
    if theorem=='qmom77':
        return S[:4]==(2,3,5,7) and k==5 and set(c)==set(H) and (
            S[-1]==13 or (S[-1] in (17,19) and set(c.values())=={1}))
    if theorem=='midmom77':return S==(2,3,5,11,13) and c=={5:1,11:1,13:1}
    if theorem=='four77':return S==(2,3,5,7,11,13) and c=={5:1,7:1,11:1,13:1}
    if theorem=='double71377':
        return (S==(2,3,5,7,13) and c=={5:1,7:2} and P=={13}) or (
            S==(2,3,5,7,11,13) and c=={5:1,7:2,11:1} and P=={13} and m<=2)
    if theorem=='mix571177':
        return k==4 and S[:3]==(2,5,7) and j==1 and S[-1] in c and 10 in E and m<=4
    if theorem=="packet71176":return k==4 and m==6 and set(c)&{7,11}
    if theorem=="twins76":return k==4 and m==6 and len(c)>=2 and sum(S[1:])<=69
    if S[:2]!=(2,3):return False
    if theorem=='single77':
        return (H==(5,7,13) and m in (1,2) and c=={5:1,7:1} and P=={13}) or (
            H==(5,7,17) and m in (1,2) and c=={5:1,7:2} and P=={17}) or (
            H==(5,11,13) and m==4 and c=={5:1,11:1} and P=={13})
    if theorem=='mixedsmall77':
        return H==(5,7) and m<=3 and j==1 and 10 in E
    if theorem=='smallm77':
        return H==(5,7) and m<=3 and j==1 and P=={5} and h[2]>(1,2,2,3)[m]
    if theorem=='twoq77':
        return (H==(5,7,13) and m<=3 and j and c.get(13)==1 and A=={10}) or (
            H==(5,7,17) and m in (1,2) and c=={5:1,7:1} and P=={17})
    if theorem=='mix72577':return H==(5,7) and c=={5:1} and A=={14} and m==2
    if m==4:
        if theorem=='iso77':return H in ((5,11),(5,13)) and a>2 and len(P)==len(c)==1 and set(c.values())=={1}
        if theorem=='mix51177':return H==(5,11) and c=={11:1} and 10 in E
        if theorem=='mix57s77':return H==(5,7) and P=={7} and 10 in E
        if theorem=='mixfour77':return H==(5,7) and j==1 and 10 in E
        if theorem=='mixed477':return H==(5,7) and ((A=={30} and j==1) or (A=={14} and c=={5:1}))
        if theorem=='five1117':return H==(5,11,17) and c=={5:1,11:1,17:1}
        if theorem=='singleshort477':return H==(5,11,13) and c=={5:1,11:1} and P=={13}
        if theorem=='single175711':return H==(5,7,11,17) and c=={5:1,7:2,11:1} and P=={17}
        if theorem=='double71177':return H==(5,7,11) and c=={5:1,7:2} and P=={11}
        if theorem=='mixtriple77':return H[:2]==(5,7) and H[2:] in ((11,),(13,),(17,),(11,13)) and j==2 and set(H[2:])<=set(c)
        if theorem=='mixdouble77':return H==(5,7,11) and j in (1,2) and (
                A=={10} and c.get(11)==2 or E=={6,10,15} and c.get(11)==1)
        if theorem=='mixseven77':return H in ((5,7,11),(5,7,13)) and A=={14} and c=={5:1,H[2]:1}
        if theorem=='mixsparse77':return H in ((5,7,11),(5,7,13)) and A=={10} and j in (1,2) and P=={H[2]}
        if theorem=='mix71377':return H==(5,7,13) and A=={10} and c=={7:1,13:1}
        if theorem=='mix711first77':return H==(5,7,11) and A=={10} and c=={7:1,11:1}
    if m==6:
        if theorem=='allpacket77':return any(H==L and c==dict(zip(L,J)) for L,J,n in allpacket77.cases())
        if theorem=='packet71176':return k==4 and set(c)&{7,11}
        if theorem=='twins76':return k==4 and len(c)>=2 and sum(S[1:])<=69
        if theorem=='packets51777':return H==(5,7,17) and j in (1,2) and c.get(17)==1 and (P=={5} or A=={10})
        if theorem=='fusion713':return H==(5,7,13) and 7 in c and 13 in c
        if theorem=='q23double76':return H==(5,7,11,23) and c=={5:1,7:2,11:1,23:1}
        if theorem=='four6r77':
            return k==4 and ((P in ({5,13},{7,11}) and E=={6}) or (
                  A=={10} and lo[2]>=2 and (P=={11} or c=={13:1})))
        if theorem=='mix7r77':
            return A=={14} and H[:2]==(5,7) and k==5 and ((c=={5:1} and P=={11}) or c in (
                        {5:1,11:1},{5:1,13:1},{5:1,11:2}))
        if theorem=='mix5r77':
            return dense==1 and 10 in A and A<={10,15} and (
             P=={7} and c=={11:1} or
             not P and c in ({7:1,19:1},{7:2,19:1},{11:1,13:1},{7:1,11:1,13:1},{7:2,11:1,13:1}) or
             P=={13} and c=={7:1,11:1} or P in ({11},{13},{17}) and c in ({7:1},{7:2}))
        if theorem=='sparsesix77':
            return E=={6} and dense==1 and any(
              J==c and ({p,q}-{0})==P and h[S.index(p)]>=f and (
                 not D or (p,q,J)==(5,13,{7:2,11:1}) or (p,q) in ((11,19),(13,17)) and J=={5:1,7:1})
              for p,q,J,f,D,U,V in six77.entries())
    return False

def refined():
    assert not exact
    def child(u=2,v=2,dig=None,extra=()):
        return (tuple(max(t,b) for t,b in zip(lo,(u,v,*extra,*([1]*k)))),dig or h,0)
    def both(U,V):
        if a>=U or b>=V:return [child()]
        return [child(U,2),child(2,V)]
    if S==(2,3,5,7) and c=={7:1} and m<=3:
        assert b>=11 and P=={5}
        t=[child(2,59 if not m else 121)]
        if m<3:t.append(child(9))
        elif a==3:t.append(((3,15,3,1),(1,1,3,1),1))
        return 'smallm77',t
    assert E=={6} and dense==1
    if m==4 and S==(2,3,5,7) and P=={5,7}:
        return 'lowcrt77',[child(u,v,(1,1,g,d)) for g,d in ((1,1),(2,1),(1,2))
               for u,v in ((44,2),(2,80)) if d!=g or u==2]
    if m==4 and k==4:
        assert a==2 and b>=11 and len(P)==1 and set(c.values())=={1}
        V={(5,7):128,(5,11):36,(11,5):48}[next(iter(P)),next(iter(c))]
        return 'lowcrt77',[child(2,V)]
    if m==2:
        assert H==(5,7,13) and c=={5:1,13:1} and P=={7}
        return 'lowcrt77',both(118,128)
    if m==4:
        if H==(7,11,13) and c=={7:1,11:1,13:1}:return 'unit71113',both(26,25)
        for p,q,J,f,D,U,V in release.CUTS:
            if c!=J or P!={p,q}-{0} or h[S.index(p)]<f:continue
            terms=both(U,V)
            if H==(5,7,13) and c=={7:1,13:1} and h[2]==1:
                terms += [(L,(1,1,2,1,1),0) for L,D,flag in terms]
            return 'digit477',terms
        raise AssertionError(('m4',S,c,h))
    assert m==6 and a>=3
    if P=={5,11} and k==4:return 'four6r77',both(112,112)
    for p,q,J,f,D,U,V in six77.entries():
        if c!=J or P!={p,q}-{0} or h[S.index(p)]!=f:continue
        terms=both(U,V)
        if H==(5,7,13) and P=={5,13}:
            terms=[child(max(L[0],4),L[1],(1,1,g,h[3],h[4]),(9,1,7) if g==1 and j==2 else ())
                   for L,d,flag in terms for g in (1,2)]
        return 'sparsesix77',terms
    raise AssertionError(('m6',S,c,h))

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
print('Direct rows',sum(direct.values()),len(direct),'theorems')
for name,total in sorted(direct.items()):print(name,total)
print('Recursion',len(by_parent),'parents',len(jobs),'assignments',len({int(v['job']) for v in jobs}),'jobs')
print('Changed ranges',sorted(changes.items()),'children per modified profile',sorted(counts.items()))
print('Every listed profile matches a theorem or a covering family of children.')
