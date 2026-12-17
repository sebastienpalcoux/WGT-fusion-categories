"""Late theorem dispatch and extra exponent splits for the rank-76 census."""
from collections import Counter, defaultdict
import smallm77, allpacket77, six77
import out77
import release


class Profile:
    def __init__(self,row):
        self.row=row
        rank,self.m,k=row[:3]
        assert rank==76
        self.S=row[3:3+k]
        i=3+k
        self.edges=set(row[i+1:i+1+row[i]])
        i+=1+row[i]
        self.J={p:j for p,j in zip(self.S,row[i:i+k]) if j}
        i+=k
        self.dense=row[i]
        self.sparse={q for q in self.S if q>=5 and self.dense%q and
                     q not in self.J and all(e%q for e in self.edges)}
        self.start=i+1
        self.low=row[i+1:i+k+1]
        self.digit=row[i+k+1:i+2*k+1]
        self.exact=row[-1]

    def neighbours(self,p):
        return {e//p for e in self.edges if e%p==0}


def theorem(x):
    if x.m==4 and len(x.S)>=5 and (why:=out77.exclusion(x)):
        return why
    if x.m==4 and len(x.S)>=5 and (why:=release.exclusion(x)):
        return why
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    if m==8:
        return 'eights77'
    if S==(2,3,7,11) and J.get(7)==1 and J.get(11) in (1,2):
        return 'joined77none'
    if S==(2,3,5,7,13) and len(J)==3:
        return 'qmom77'
    if S in ((2,3,5,7,17),(2,3,5,7,19)) and J=={5:1,7:1,S[-1]:1}:
        return 'qmom77'
    if S==(2,3,5,11,13) and J=={5:1,11:1,13:1}:
        return 'midmom77'
    if S==(2,3,5,7,11,13) and J=={5:1,7:1,11:1,13:1}:
        return 'four77'
    if S==(2,3,5,7,13) and J=={5:1,7:2} and P=={13}:
        return 'double71377'
    if S==(2,3,5,7,11,13) and J=={5:1,7:2,11:1} and P=={13} and m<=2:
        return 'double71377'
    if m==6:
        if S==(2,3,5,7,13) and J.get(7) and J.get(13):
            return 'fusion713'
        if len(S)==4 and {7,11}&J.keys():
            return 'packet71176'
        if len(S)==4 and len(J)>=2 and sum(S[1:])<=69:
            return 'twins76'
        if allpacket77.applies(x):
            return 'allpacket77'
        if S==(2,3,5,7,17) and J.get(7) in (1,2) and J.get(17)==1 and (
            x.neighbours(5)=={2} or 5 in P and (x.low[0]>=17 or x.low[1]>=11)):
            return 'packets51777'
        return six77.exclusion(x)
    if m==3 and len(S)>=4:
        if x.low[0]>3:
            return 'three5'
        if S==(2,3,5,7,13) and J=={7:2,13:1} and P=={5} and x.low[0]==3:
            return 'three5crt'
    if S==(2,3,5,7):
        if m==4 and J=={5:1} and x.neighbours(7)=={2}:
            return 'mixed477'
        if m==2 and J=={5:1} and x.neighbours(7)=={2}:
            return 'mix72577'
        if J=={7:1}:
            if m==4 and E=={30}:
                return 'mixed477'
            if 10 in E:
                return 'mixfour77' if m==4 else 'mixedsmall77'
            if m<=3 and 5 in P and x.digit[2]>(1,2,2,3)[m]:
                return 'smallm77'
        if m==4 and 10 in E and 7 in P:
            return 'mix57s77'
    if S==(2,3,5,11) and m==4 and J=={11:1} and 10 in E:
        return 'mix51177'
    if S in ((2,3,5,11),(2,3,5,13)) and m==4 and x.low[0]>2 and (
        J=={5:1} and P=={S[3]} or J=={S[3]:1} and P=={5}):
        return 'iso77'
    if S[:3]==(2,5,7) and len(S)==4 and m<=4 and J.get(7)==1 and S[-1] in J and 10 in E:
        return 'mix571177'
    if S==(2,3,5,7,13) and J=={5:1,7:1} and m in (1,2) and P=={13}:
        return 'single77'
    if S==(2,3,5,7,17) and J=={5:1,7:2} and m in (1,2) and P=={17}:
        return 'single77'
    if S==(2,3,5,11,13) and J=={5:1,11:1} and m==4 and P=={13}:
        return 'single77'
    if S==(2,3,5,7,13) and J.get(7) in (1,2) and J.get(13)==1 and m<=3 and x.neighbours(5)=={2}:
        return 'twoq77'
    if S==(2,3,5,7,17) and J=={5:1,7:1} and m in (1,2) and P=={17}:
        return 'twoq77'

def parts(x):
    if x.m==4 and len(x.S)>=5 and (part:=release.split(x)):
        return part
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    if m==6:
        return six77.split(x)
    if m<=3 and 5 in P and J=={7:1} and S==(2,3,5,7):
        return smallm77.parts(x)
    if E!={6} or x.exact:
        return
    def raise_low(a,b):
        z=list(x.row)
        z[x.start]=max(a,x.low[0]); z[x.start+1]=max(b,x.low[1])
        return tuple(z)
    if S==(2,3,5,7,13) and m==2 and J=={5:1,13:1} and P=={7}:
        return (raise_low(118,2),raise_low(2,128))
    if m!=4:
        return
    if S==(2,3,5,7) and P=={5,7}:
        assert x.low==(2,2,3,3) and x.digit==(1,1,1,1)
        return tuple((*x.row[:x.start],a,b,3,3,1,1,f,g,0)
                     for f,g in ((1,1),(1,2),(2,1))
                     for a,b in ((44,2),(2,80)) if a==2 or f!=g)
    if S==(2,3,5,7) and J=={7:1} and P=={5} and x.low[0]==2 and x.low[1]>=11:
        return (raise_low(2,128),)
    if S==(2,3,5,11) and P and J and set(J.values())=={1}:
        p=next(iter(P))
        assert x.digit[S.index(p)]==2 and x.low[0]==2 and x.low[1]>=11
        return (raise_low(2,36 if p==5 else 48),)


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
