from pathlib import Path
import sys,collections,itertools
sys.path.insert(0,str((Path(__file__).resolve().parents[2]/'N')))
import moments as g
data=Path(sys.argv[1])
exe=Path(sys.argv[2]).resolve()  # Path to a local build of N/orbit.cpp
tmp=Path.cwd()
count=collections.Counter()
t=list(g.candidate_graphs(data,count))
print(count)
for cap,lim in [(40,100),(400,5000)]:
 for side in 'FA':
    t=sorted(g.search(t,side,exe,tmp,cap,lim).items())
print('left',len(t))
actual=[]
for i,r in t:
 if g.cubic_pair(r): actual.append(i)
print('after cubic pair',len(actual),actual[:8])
lines=data.read_text().splitlines()
with open(str(data)+'.left','w') as f:
    for i in actual: print(lines[i],file=f)
for i,r in t:
 if i not in actual:continue
 print('try',i,r[0],len(r[1]),[s[-1] for s in r[1]],flush=True)
 try:
    if g.joint(r):print('survivor',i)
 except OverflowError:print('cap',i)
