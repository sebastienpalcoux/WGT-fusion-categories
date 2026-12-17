"""Extend only the earlier support theorems. No search over additional dimensions."""
from itertools import product
import boxes

def reason(s,e,positive):
    a,b,c=e
    if s==(2,3,7) and a<=9 and b<=7:
        return 'seven:ray'
    if s==(2,3,5):
        if a<=8 and b<=8:
            return 'family:boxes + r9:main'
        if a<=9 and b<=7:
            return 'family:boxes + f15:ordinary + ray8:all'
        if positive and a==10 and b in (6,7) and c>=6:
            return 'ray5:pos9'
    return boxes.reason(s,e,positive)

def antichain(support,modes):
    caps=(boxes.FIVE_CAP+2,12,12)
    bad=[]
    for v in product(*(range(5,h+1) for h in caps)):
        if any(all(x<=y for x,y in zip(w,v)) for w in bad):continue
        if any(not reason(support,v,k) for k in modes):bad.append(v)
    return bad

def main():
    for s in ((2,3,5),(2,3,7),(2,5,7)):
        both=antichain(s,(False,True))
        old=boxes.ceilings(boxes.antichain(s,(False,True)))
        new=boxes.ceilings(both)
        assert all(any(all(a<=b for a,b in zip(x,y))for y in new)for x in old)
        if s==(2,3,5):assert (12,6,6) in both
        print(s,'maximal boxes',new)
if __name__=='__main__':main()
