"""Final profile exclusions and small-multiplicity exponent splits."""
from collections import defaultdict
import lateparts


class Profile:
    def __init__(self,row):
        self.row=row
        rank,self.m,k=row[:3]
        assert rank==75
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

    def exclusion(self):
        m,S,J,P=self.m,self.S,self.J,self.sparse
        if (theorem:=lateparts.extra(self)):
            return theorem
        if len(S)>=4 and m==3 and self.low[0]>=4:
            return 'three5'
        if S==(2,3,5,7,13) and m==3 and J=={7:2,13:1} and P=={5} and self.low[0]==3:
            return 'three5crt'
        if S==(2,3,5,7) and J=={7:1}:
            if m==6:
                return 'sevenm676'
            if m==3 and 10 in self.edges:
                return 'threefours76'
            if m==2 and 10 in self.edges:
                return 'smallm76'
            if 5 in P and m<=3 and self.digit[2]>(1,2,2,3)[m]:
                return 'two76'
        if S==(2,3,5,7,11,23) and m==6 and J=={5:1,7:2,11:1,23:1}:
            return 'q23double76'
        if S==(2,3,5,13) and m==6 and P=={5,13}:
            return 'dual76six'
        if len(S)!=5 or S[:3]!=(2,3,5):
            return
        q,Q=S[3:]
        if q==7 and Q in (17,19) and J=={5:1,7:1,Q:1}:
            return "highq76"
        if (q,Q)==(11,17) and m>=3 and J=={5:1,11:1,17:1}:
            return 'five1117'
        if (q,Q)==(7,11) and J=={5:1,7:2} and 11 in P:
            return 'double71175'
        if (q,Q)==(7,11) and m==6 and J=={5:1,11:1} and self.neighbours(7)=={2}:
            return 'mixed711moment'
        if q==7 and m<=3 and self.neighbours(5)=={2}:
            if Q==11 and J in ({7:1,11:2},{7:2,11:2}):
                return 'smallm76'
            if Q==13 and J in ({7:1,13:1},{7:2,13:1}):
                return 'smallm76'
        if Q in P and (q,Q,m,J.get(q)) in (
              (7,13,1,1),(7,13,2,1),(7,17,1,2),(7,17,2,2),(11,13,4,1)):
            if J=={5:1,q:J[q]}:
                return 'smallm76'

    def expand(self):
        parts=lateparts.refine(self,Profile)
        if parts:
            yield from parts
            return
        if (self.S==(2,3,5,7) and self.J=={7:1} and self.m in (2,3)
            and self.sparse=={5} and self.low[1]>=11):
            assert not self.exact
            if self.low[1]<121 and self.low[0]<9:
                if self.m==2:
                    yield (*self.row[:self.start],9,*self.row[self.start+1:])
                yield (*self.row[:self.start+1],121,*self.row[self.start+2:])
                return
        yield self.row


def separate(rows):
    skips=defaultdict(list)
    active=[]
    count=0
    for i,row in enumerate(rows):
        item=Profile(row)
        name=item.exclusion()
        if name:
            skips[name].append(i)
        else:
            refined=list(item.expand())
            assert refined
            count+=len(refined)-1
            active.extend(refined)
    assert len(rows)+count==len(active)+sum(map(len,skips.values()))
    print('Profiles added in final exponent splits',count)
    return skips,list(enumerate(active))
