"""Tiny diagnostic for the reflected secondary F screen. See SCREEN-REVIEW.md."""
from collections import Counter
from pathlib import Path
import runpy
import tempfile
from math import gcd
from itertools import product
import subprocess as sp
import sys

HERE=Path(__file__).resolve().parent
N=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE.parent/'N'
sample=HERE/'screen-sample.txt'
G=runpy.run_path(str(N/'moments.py'))
assert __debug__
src=(N/'screen.cpp').read_text()
anchor='bool can=modsys::solve();'
assert src.count(anchor)==1
block=r'''
    auto show=[](auto const& v){for(auto x:v)cerr<<" "<<x;cerr<<"\n";};
    cerr<<"test "<<inspected<<" "<<current.size()<<" "<<cols.size()<<"\n";
    for(auto id:current){
        cerr<<atoms[id].m;
        for(int i=0;i<n;i++)cerr<<" "<<atoms[id].c[i];
        cerr<<"\n";
    }
    show(modsys::mod); show(modsys::target);
    for(auto& col:cols){show(col.wt); show(col.vals);}
    bool can=modsys::solve();
    cerr<<"fits "<<int(can)<<"\n";
'''
with tempfile.TemporaryDirectory() as work:
    cpp=Path(work)/'test.cpp'
    cpp.write_text(src.replace(anchor,block))
    exe=Path(work)/'test'
    sp.run(['g++','-std=c++20','-O0','-I',str(N),str(cpp),'-o',str(exe)],check=True)
    p=sp.run([exe],input=sample.read_bytes(),capture_output=True,check=True)
    assert p.stdout.splitlines()==sample.read_bytes().splitlines()[-1:]
    skipped=sp.run([exe,'0'],input=sample.read_bytes(),capture_output=True,check=True)
    assert skipped.stdout==sample.read_bytes()
    skipped=sp.run([exe,'5000','0'],input=sample.read_bytes(),capture_output=True,check=True)
    assert skipped.stdout==sample.read_bytes()
    print('Forced call and fit limits retained all eight records.')

def code(c):
    m,v=c
    return (m,v[0],*v[1:])
def get_case(r):
    A,S,H=r
    d=[G['xdegree'](a,k,A) if a else 0 for a,k,*_ in S]
    c=(A,S,H,[],d)
    R=G['AF'](c)[1]
    rows=list(G['pick'](c,R,'F'))
    comps=Counter(tuple(sorted(map(code,F))) for F in G['covers'](c,R,rows))
    return c,rows,comps
checks=[get_case(r) for r in G['readgraphs'](sample)]

def equation(c,rows):
    A,S,H,_,d=c
    w=[1]+[m for *_,m in S]
    n=len(w)
    # True coordinates, using (T - 18I), with all terms moved to the left.
    L=G['forms'](*c[:3])[1]
    for i in range(n):L[i][i]-=27*w[i]
    choices=[(1,)]+[G['degcandidates'](a,k,A,m) for a,k,*_,m in S]
    mod=(243,)+tuple(81*m*gcd(*v) for m,v in zip(w[1:],choices[1:]))
    # Multiply the homogeneous equations by -J, and negate every proper degree.
    def J(v,sgn=1):
        return tuple(((sgn if i==0 else -sgn)*x)%mod[i] for i,x in enumerate(v))
    target=[0]*n
    terms=[]
    for v,col in zip(choices,zip(*L)):
        if len(v)==1:
            for j,x in enumerate(col):target[j]-=v[0]*x
        else:terms.append((J(col),tuple(sorted(-x for x in v))))
    groups={}
    for m,*row in rows:
        v=G['opts'](row,A,m,d)
        col=J([m*x for x in row])
        groups[col]={s-x for s in groups.get(col,{0}) for x in v}
    for col,v in groups.items():
        terms.append((col,tuple(sorted(v))))
    return mod,J(target,-1),sorted(terms)

def brute(mod,target,terms):
    # Independent modular solver for the tiny fixed instances only.
    groups=[[],[]];sizes=[1,1]
    for c,v in sorted(terms,key=lambda t:-len(t[1])):
        j=int(sizes[1]<sizes[0])
        groups[j].append((c,v))
        sizes[j]*=len(v)
    assert max(sizes)<100000
    def vals(items):
        for x in product(*(v for c,v in items)):
            yield tuple(sum(s*c[i] for s,(c,v) in zip(x,items))%q for i,q in enumerate(mod))
    L=set(vals(groups[0]))
    return any(tuple((t-x)%q for t,x,q in zip(target,u,mod)) in L for u in vals(groups[1]))

lines=iter(p.stderr.decode().splitlines())
def vector():return tuple(map(int,next(lines).split()))
attempts=Counter()
results=Counter()
for s in lines:
    if s.startswith('records '):
        print(s)
        continue
    tag,j,n,k=s.split()
    assert tag=='test'
    j=int(j)
    rows=[]
    for _ in range(int(n)):
        m,l,*v=vector()
        rows.append((m,l,*[-x for x in v]))
    rows=tuple(sorted(rows))
    mod=vector()
    target=vector()
    terms=sorted((vector(),tuple(sorted(vector()))) for _ in range(int(k)))
    case,atoms,comps=checks[j]
    assert comps[rows]>0
    comps[rows]-=1
    assert equation(case,rows)==(mod,target,terms)
    attempts[j]+=1
    tag,passed=next(lines).split()
    assert tag=='fits'
    assert brute(mod,target,terms)==int(passed)
    results[j]+=int(passed)
for j,(case,atoms,comps) in enumerate(checks):
    if j<7:
        assert not any(comps.values()) and results[j]==0
    else:assert results[j]==1
    print(j,'true vacuum',case[0],'atoms',len(atoms),'matched jobs',attempts[j],
          'unneeded jobs',sum(comps.values()),'passes',results[j])
