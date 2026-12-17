"""Check the neutral degree descriptions for nonprincipal blocks."""
from collections import Counter
import sys

def rows(path):
    with open(path) as f:
        for line in f:
            r,c,w,sig,*data=map(int,line.split())
            assert w==0
            m=r+c
            s,d=data[:2*m:2],data[1:2*m:2]
            assert len(data)==2*m+r*r+c*r
            low=tuple(sorted(abs(x) for x,k in zip(d[:r],s[:r]) for _ in range(k)))
            high=tuple(sorted(3*abs(x) for x,k in zip(d[r:],s[r:]) for _ in range(k)))
            yield low,high

def verify(oriented):
    table=Counter()
    for name in ("many.cases","lo.cases"):
        for low,high in rows(name):
            table[low,high]+=1
            assert all(x%7==0 for x in low+high) or (
                all(x%5==0 for x in low+high) and
                [x for x in low if x%7]==[20])
    assert sorted(table.values())==([2,12,16,34,148] if oriented else [])
    print("Neutral degree patterns",len(table))
    for (low,high),count in sorted(table.items()):
        print("Low",*low,"high",*high,"count",count)

if __name__=="__main__":
    verify(sys.argv[1]=="oriented")
