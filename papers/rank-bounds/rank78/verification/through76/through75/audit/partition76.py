"""Check direct hypotheses and changes to exponent ranges in the final tables.

Run in the audit directory or give a path to it. This verifier reads only
the decoded tuples. The implications are in the accompanying manuscript.
"""
from collections import Counter,defaultdict
from pathlib import Path
import csv,sys
assert __debug__ and len(sys.argv)<=2
root=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parent
def read(name):
    with (root/(name+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def vec(s):
    return tuple(map(int,s.split(','))) if s!='-' else ()
profiles=read('profiles')
jobs=read('recursive')
assert len(profiles)==2448 and len(jobs)==2012
by_parent=defaultdict(list)
for n,job in enumerate(jobs):
    assert int(job['job'])==n
    p=int(job['preliminary'])
    assert p in range(len(profiles))
    by_parent[p].append(job)
direct=Counter()
changes=Counter()
counts=Counter()
special=[]
def covered():
    if theorem=='three5':
        return k>=4 and m==3 and a>=4
    assert S[:2]==(2,3)
    if theorem=='highq76':
        return H in ((5,7,17),(5,7,19)) and c=={p:1 for p in H}
    if theorem=='five1117':
        return H==(5,11,17) and c=={5:1,11:1,17:1} and m>=3
    if theorem=='double71175':
        return H==(5,7,11) and c=={5:1,7:2} and P=={11}
    if theorem=='two76':
        return H==(5,7) and c=={7:1} and P=={5} and m<=3 and h[2]>(1,2,2,3)[m]
    if theorem=='threefours76':
        return H==(5,7) and c=={7:1} and m==3 and 10 in E
    if theorem=='smallm76':
        if m==2 and H==(5,7) and c=={7:1} and 10 in E:
            return True
        if m<=3 and A=={10} and j in (1,2):
            if H==(5,7,11) and c=={7:j,11:2}:return True
            if H==(5,7,13) and c=={7:j,13:1}:return True
        if len(H)!=3 or H[0]!=5:return False
        q,p=H[1:]
        return P=={p} and c=={5:1,q:c.get(q)} and (q,p,c.get(q),m) in (
            (7,13,1,1),(7,13,1,2),(7,17,2,1),(7,17,2,2),(11,13,1,4))
    if m==4:
        return {
            'sparse472':H==(5,7) and E=={6,10} and P=={7},
            'mixsparse476':H==(5,7,11) and E=={6,10} and P=={11} and j in (1,2),
            'mixed754':H==(5,7,11) and E=={6,14} and c=={5:1,11:1},
            'mixedfour76':H==(5,7) and ((c=={7:1} and 10 in E and (15 in E or 6 not in E)) or
                                         (c=={5:1} and E=={14})),
            'mixedfourfinish76':H==(5,7) and c=={7:1} and E=={6,10},
            'mix51176':H==(5,11) and c=={11:1} and 10 in E,
            'mixdouble76':H==(5,7,11) and c=={7:j,11:2} and j in (1,2) and A=={10},
            'mix71376':H==(5,7,13) and c=={7:j,13:1} and j in (1,2) and A=={10},
            'triple571176':H==(5,7,11) and c=={7:j,11:1} and j in (1,2) and E=={6,10,15},
            'packetmix76':H==(5,7,11) and j==2 and c.get(11) in (1,2) and P=={5},
            'mixtrans76':H==(5,7,11) and c=={7:2,11:1} and A=={10}
        }.get(theorem,False)
    if m==6:
        if theorem=='mixother76':
            return ((H==(5,11) and P=={11}) or (H==(5,13) and c.get(13)==1)) and A=={10} and lo[2]>=2 or (
                 (H==(5,7,11) and P=={11} or H==(5,7,13) and c.get(13)==1)
                 and c.get(5)==1 and A=={14})
        if theorem=='mixhub76':
            return 10 in E and (H==(5,7,11) and c=={11:1} and P=={7}
                    or H==(5,7,19) and j in (1,2) and c.get(19)==1 or H==(5,11,13) and c=={11:1,13:1})
        if theorem=='mixsparse76':
            return j in (1,2) and 10 in E and (H in ((5,7,11),(5,7,13),(5,7,17)) and P=={H[-1]}
                    or H==(5,7,11,13) and c.get(11)==c.get(13)==1)
        return {
            'sevenm676':H==(5,7) and j==1,
            'dual76six':H==(5,13) and P=={5,13},
            'q23double76':H==(5,7,11,23) and c=={5:1,7:2,11:1,23:1},
            'mixed711moment':H==(5,7,11) and c=={5:1,11:1} and A=={14},
            'odd71376':H==(5,7,13) and 7 in c and 13 in c and P=={5},
            'packets517':H==(5,7,17) and j in (1,2) and c.get(17)==1 and P=={5} and (a>=17 or b>=11),
            'mixedshape76':H==(5,7,13) and c=={7:1,13:1} and 10 in E,
        }.get(theorem,False)
    return False

def refined():
    assert not exact and S[:2]==(2,3)
    def lows(*values):
        return tuple(max(x,y) for x,y in zip(lo,values))+lo[len(values):],0
    def both(x,y):return sorted([lows(x,b),lows(a,y)])
    if m in (2,3):
        assert H==(5,7) and P=={5} and c=={7:1} and b>=11
        return ('two76',both(9,121) if m==2 else [lows(a,121)])
    if m==4:
        if H==(5,7):
            assert c=={5:1} and E=={6,14} and lo[0]==2
            return ('mixedtight',[lows(2,29,1,3),lows(3,24,1,3)])
        if H==(5,7,11):
            assert c=={7:1,11:1} and A=={10} and lo==(2,2,1,1,1)
            return ('mixtrans76',sorted([lows(22,2,3),lows(2,22,3),((3,11,3,1,1),1),((13,21,3,1,1),1)]))
        if H==(7,11,13):
            assert c=={7:1,11:1,13:1} and E=={6}
            special.append((a,b))
            return ('unit71113',[lows(26,7) if a==17 else lows(2,25)])
        assert H==(5,7,11,17) and c=={5:1,7:1,11:1} and E=={6} and P=={17}
        return ('singlemixed76',both(120,120))
    assert m==6 and E=={6} and dense==1
    if P=={5,13} and c in ({7:1},{7:2}):
        f=(3,1,3) if j==1 else (9,1,7)
        return ('pairsfast76',sorted([lows(112,2,*f),lows(4,112,*f)]))
    # Packet indices and required lower digits in the sparse table.
    templates=[
        ({7:1},{5:2,11:1}),({7:2},{5:2,11:1}),({5:1,11:2},{7:2}),
        ({5:1},{7:2,13:1}),({5:1},{7:1,17:1}),({5:1},{11:1,13:1}),
        ({7:2,13:1},{11:1}),({7:1,11:1,13:1},{5:2}),({7:2,11:1},{5:1,13:1}),
        ({5:1,11:1},{7:1,13:1}),({5:1,7:1,13:1},{11:2}),({5:1,7:2,13:1},{11:2}),
        ({5:1,11:1,17:1},{7:1})]
    assert (c,{p:h[S.index(p)] for p in P}) in templates
    return ('sparse-table76',both(58 if c=={5:1,11:2} else 60,36))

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
    actual=sorted((vec(v['exponents']),int(v['exact_flag'])) for v in children)
    if actual==[(lo,exact)]:
        assert children[0]['refined']=='0'
    else:
        theorem,expected=refined()
        assert actual==expected and all(v['refined']=='1' for v in children),(n,actual,expected)
        counts[len(children)]+=1
        changes[theorem]+=1
assert sorted(special)==[(2,11),(17,7)]
assert sum(direct.values())==468 and len(direct)==28 and len(by_parent)==1980
assert counts=={1:6,2:26,4:2}
print('Direct hypotheses',sum(direct.values()),'profiles in',len(direct),'groups')
for key,value in sorted(direct.items()):print('sq:'+key,value)
print('Refined profiles by child count',sorted(counts.items()))
for key,value in sorted(changes.items()):print('sq:'+key,value)
print('All decoded rows accounted for.')

