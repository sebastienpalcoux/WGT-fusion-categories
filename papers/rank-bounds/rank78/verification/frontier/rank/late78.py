"""Rank 77 direct exclusions, CRT refinements and unique child ownership."""
from collections import defaultdict
from late77 import Profile
import late77
import lowcost78, smallm78, jointlow78, six78, out78, mfour78


def theorem(x):
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    if m==8:return 'eights78'
    if m==3 and len(S)>=4 and x.low[0]>3:return 'three5'
    if S==(2,3,7,11) and J.get(7)==1 and J.get(11) in (1,2):return 'joined77none'
    if S==(2,3,5,7,13) and len(J)==3:return 'qmom77'
    if S in ((2,3,5,7,17),(2,3,5,7,19)) and J=={5:1,7:1,S[-1]:1}:return 'qmom77'
    if S==(2,3,5,11,13) and J=={5:1,11:1,13:1}:return 'midmom77'
    if S==(2,3,5,7,13) and J=={5:1,7:2} and P=={13}:return 'double71377'
    if S==(2,3,5,7,11,13) and J=={5:1,7:1,11:1,13:1}:return 'four78'
    if S==(2,3,5,7,11) and J=={5:1,7:1,11:2}:
        assert min(x.low[:2])>=2
        return 'eleven78'
    if S[:2]==(2,3) and len(S)==5 and J in ({5:1,11:1,13:2},{5:1,11:1,19:1},{5:1,13:1,17:1}):
        assert min(x.low[:2])>=2
        return 'threeq78'
    if (why:=lowcost78.exclusion(x)):return why
    if m==6:return six78.exclusion(x)
    if (why:=out78.exclusion(x)):return why
    if m<=3:return smallm78.exclusion(x) or jointlow78.exclusion(x)
    if m==4 and len(S)==4:
        if S in ((2,3,5,11),(2,3,5,13)) and J=={S[-1]:1} and 10 in E:
            return 'quad78large'
        if S==(2,5,7,11) and J=={7:1,11:1} and 10 in E:
            return 'quad78pair'
        return {'iso77':'iso77','mixfour77':'quad78mix','mix57s77':'quad78sparse',
             'mixed477':('quad78-triple' if 30 in E else 'quad78seven')}.get(late77.theorem(x))
    if mfour78.covers(x):return mfour78.exclusion(x)


def parts(x):
    if x.m==6:return six78.split(x)
    if mfour78.covers(x):return mfour78.split(x)
    if x.m==4 and len(x.S)==4:return late77.parts(x)
    if x.m<=3:return smallm78.parts(x) or jointlow78.split(x)

def classify(rows):
    route=[]
    owners=defaultdict(list)
    for i,r in enumerate(rows):
        x=Profile(r)
        how=theorem(x)
        if how:
            route.append(how)
            continue
        jobs=parts(x)
        if jobs is None:
            jobs=(r,)
        assert jobs
        route.append('recursive')
        for u in jobs:
            assert 30 not in Profile(u).edges
            owners[u].append(i)
    return route,dict(owners)


def separate(rows):
    route,owners=classify(rows)
    groups=defaultdict(list)
    for i,name in enumerate(route):
        if name!='recursive':
            groups[name].append(i)
    parents=route.count('recursive')
    children=sum(map(len,owners.values()))
    print('Recursive profiles',parents,'children',children,'distinct',len(owners))
    return dict(groups),list(enumerate(owners))
