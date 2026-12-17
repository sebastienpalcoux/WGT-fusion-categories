"""The exceptional shifts with mixed five and four fours."""
from itertools import product,combinations
from math import gcd
from collections import Counter
from functools import lru_cache
@lru_cache(maxsize=None)
def opts(i):
 for_a=[]
 for a,b in product(range(6),range(4)):
    d=2**i*3**a*5**b
    if not (a or b):continue
    if d%7 in (1,6):for_a.append(d if d%7==6 else -d)
 return sorted(for_a)

def step(T=-74,left=4,start=(1,0),existing=(-225,300)):
    assert T
    if left==0:return
    for i in range(start[0],(abs(T)&-abs(T)).bit_length()):
        for x in opts(i):
            if left<4 and (i,x)<start:continue
            if any(gcd(x,y)<4 for y in existing):continue
            if left==1:
                if x==T:yield existing+(x,)
                continue
            yield from step(T-x,left-1,(i,x),existing+(x,))
def passed(s):
    if not any(x%5 for x in s)or not any(x%3 for x in s):return False
    return True
def v(x,p):
    k=0
    while x%p==0:k+=1;x//=p
    return k
def verify():
    survivors=[]
    C=Counter()
    for s in step():
        C[0]+=1
        if not passed(s):continue
        C[1]+=1
        if len(set(s))==6 and sum(x>0 for x in s)!=3:continue
        C[2]+=1
        f=[s.count(x)==1 for x in s]
        A=max(5,max(v(x,2)for x in s))
        for mask in range(3,64,4):
            def has(i):return mask>>i&1
            if any((x%15)and has(i)for i,x in enumerate(s)):continue
            if (sum(x for i,x in enumerate(s)if has(i))-1)%2**A:continue
            if any((f[i]or f[j])and has(i)and has(j)and gcd(s[i],s[j])<=7 for i,j in combinations(range(6),2)):continue
            survivors.append((s,A,mask))
    assert C=={0:23,1:23,2:15}
    assert survivors==[((-225,300,-750,-540,216,1000),5,15)]
    print("Four fours, exceptional shifts 23 15 1")
if __name__=="__main__":verify()
