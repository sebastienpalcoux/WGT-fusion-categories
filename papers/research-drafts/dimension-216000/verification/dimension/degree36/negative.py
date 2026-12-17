"""The remaining intersections at p = 5 and p = 7 in the negative case."""
from collections import Counter
from math import gcd
from shapelist import records

def nonsingular(M):
    if not M:return True
    for i,row in enumerate(M):
        if not row[0]:continue
        A=[[r[j]*row[0]-r[0]*row[j]for j in range(1,len(row))]
           for k,r in enumerate(M) if k!=i]
        return nonsingular(A)
    return False

def multiply(B,x):
    return [sum(a*b for a,b in zip(row,x))for row in B]

def data():
    for k,n,r,B in records(False):
        if all(x%105==0 for x in r[:n]):continue
        if any((x+2*y)%315 for x,y in zip(multiply(B,r),r[:n])):continue
        yield k,n,r,B

def choices(n,r,B,p):
    mask=sum(1<<i for i,x in enumerate(r[:n])if x%(p*p) and abs(x)!=p)
    w=multiply(B,r)
    def residue(v,I):
        if any(y%gcd(x,p*p)for y,x in zip(v,r)):return
        s={y//gcd(x,p*p)*pow(4*x//gcd(x,p*p),-1,p)%p
           for i,(x,y) in enumerate(zip(r,v)) if I>>i&1}
        if len(s)==1:return s.pop()
    m=mask
    while m:
        y=[x*(m>>i&1)for i,x in enumerate(r[:n])]
        v=multiply(B,y)
        if residue(v,m)==p//2 and residue(w,m)!=None:
            yield y
        m=(m-1)&mask

def test(ds,p):
    modulus=3*(35//p)
    counts=Counter()
    exceptional=[]
    for k,n,r,B in ds:
        if all(x%modulus==0 for x in r[:n]):continue
        for y in choices(n,r,B,p):
            if all(x%modulus==0 for x in y):continue
            counts[k]+=1
            N=[i for i,x in enumerate(y) if x%p]
            assert nonsingular([[B[i][j]-3*(i==j)for j in N]for i in N])
            centered=[(x+modulus//2)%modulus-modulus//2 for x in y]
            if any(x+2*c for x,c in zip(multiply(B,centered),centered)):
                assert k==18 and p==5 and not N and sum(x!=0 for x in y)==5
                exceptional.append((tuple(y),sum(y)))
    print('negative intersections',p,sum(counts.values()),sorted(counts.items()))
    print('exceptional',sorted(exceptional))
    assert len(exceptional)==(4 if p==5 else 0)

if __name__=='__main__':
    ds=list(data())
    print('negative blocks',len(ds),sorted(Counter(k for k,n,r,B in ds).items()))
    for p in (5,7):test(ds,p)
