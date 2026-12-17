"""Theorem routing for the 78th rank, after the early exclusions."""
from collections import defaultdict
from late77 import Profile
import late77,late78
import low79,low71379,smallm79,single79
import mixed79,mixed479
import mfour79,quad579,dense579,quadroutes79
import six79,quaddual79,projection379

def theorem(x):
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    if m==8:return 'eights79'
    if len(S)==3:
        assert all(not (e%2) and e//2 in S for e in E)
        return 'three79'
    if m==3 and x.low[0]>3:return 'three5'
    if projection379.applies(x):return 'projection379'
    if S==(2,3,7,13) and 7 in J and 13 in J:return 'joined713none'
    if S==(2,3,5,7,11,13) and J=={5:1,7:1,11:1,13:2}:
        assert min(x.low[:2])>=2
        return 'fourend79'
    if S==(2,3,5,7,11,23) and J.get(7)==2 and J.get(11)==J.get(23)==1:
        assert min(x.low[:2])>=2
        return 'mix2379'
    if m==4 and len(S)==4:
        if late77.theorem(x)=='iso77':return 'iso77'
        if dense579.applies(x):return 'dense579'
        return quadroutes79.theorem(x) or quad579.exclusion(x)
    if (label:=mixed79.exclusion(x)):return label
    if m==6:return six79.exclusion(x)
    if m==4:return mfour79.exclusion(x)
    assert m<=3
    if (label:=mixed479.exclusion(x)):return label
    if (label:=smallm79.exclusion(x) or single79.exclusion(x)):return label
    label=late78.theorem(x)
    if label in ('joined77none','qmom77','midmom77','four78','eleven78',
                 'threeq78','h7q78','double71377'):return label
    if label=='single78' and S[-1]>=17:return 'low79'
    if low79.projection(x)==():return 'digit79'

def parts(x):
    if x.m==4 and len(x.S)==4:return quaddual79.parts(x)
    if x.m==6:return six79.split(x)
    if mfour79.covers(x):return mfour79.split(x)
    if x.m<=3:return low71379.split(x) or smallm79.parts(x) or low79.projection(x)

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
