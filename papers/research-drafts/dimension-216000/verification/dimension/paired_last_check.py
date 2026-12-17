from itertools import combinations_with_replacement as choose, product
def sums(L,t):
 for s in product(*[([d,-d]) for d in L]):
  T={0}
  for x in s:
   if x%9 and (t or abs(x)!=15 or L.count(15)>=5):
    T|={(r+x)%27 for r in T}
  for y in T:yield sum(s),y
O=sorted(3**a*5**b for a in (1,2,3) for b in (1,2,3))
S=sorted(set(2*x for x in O if x%125)|set(4*3**a*5**b for a in (0,1,2,3) for b in (1,2,3)))
for reject in (0,1):
 for t in (2,4):
  ans=[set(),set()]
  data={}
  for k in (1,-3):
   B=(16 if k==1 else 24)//t-k*k
   if B<=0:continue
   for f in range(1,B+1,2):
    Z={}
    for r in range((B-f)//(4//t)+1):
     for V in choose(S,r):
      if sum(4//t if x%125 else 4 for x in V)>B-f:continue
      for d,p in sums(V,1):
       for j in (-1080,1080):
        z=k+d+216*(k==1)+j
        Z.setdefault(((-z)%3456,(-k-p)%27),set()).add(0)
        Z.setdefault(((1728-z)%3456,(-k-p)%27),set()).add(1)
    for L in choose(O,f):
     for d,p in sums(L,reject):
      for g in Z.get((d%3456,p),()):
       ans[g].add(L)
  print(reject,t,len(ans[0]),len(ans[1]),ans[0],ans[0]&ans[1],flush=True)

