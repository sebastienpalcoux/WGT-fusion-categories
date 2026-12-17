from nonsquare import census, F
from collections import Counter
def verify():
 limits=Counter()
 for k,row in enumerate(census(78)):
  if k<5:continue
  for u,w in row:
    if u<2:continue
    limits[k]+=1
    if k in (5,6):
        T,S,P,m,h,jj=w
        if T==(3,5,7,13):
            assert h<=8 and (h<=5 or (5 in P and u<F('2.036')))
            assert h<6 or u-6*(F(1,36)-F(1,81))<2
            continue
        assert T==(3,5,7,11) and h<=17 and (h<16 or 5 in P)
        for r in (5,7,11):
            if r==5 and r in P:continue
            n=2*(r-1)+2*(r in P)
            if n>h:continue
            b=r if r in P else 2*r if r in S else r*r
            assert u-n*(F(1,36)-F(1,b*b))<2
        continue
 print('U4',limits)
assert F(4,36)+F(8,25)+F(12,49)+F(20,121)+F(24,169)+F(2,4)+F(8,16)<2
assert F(8,25)+F(12,49)+F(20,121)+F(24,169)+F(2,4)+F(8,16)+F(3,400)+F(1,10**5)<2
if __name__=='__main__':verify()
