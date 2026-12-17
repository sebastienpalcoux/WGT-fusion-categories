"""List the C++ hypotheses and compare their scope with the mathematical tables.

Pass the rank directory. The temporary driver calls readjob() unchanged and
does not invoke search or consume any saved proof output. Its masks are
translated into ordinary prime divisors for this independent scope check.
"""
import sys
import subprocess
import tempfile
from math import prod
from pathlib import Path
assert __debug__ and len(sys.argv)==2
src=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(src))
import census, power477, release
from contextlib import redirect_stdout
import io
with redirect_stdout(io.StringIO()):
    groups,cases=census.late77.separate(list(census.jobs()))
assert len(cases)>0
flags='''narrow5 three5 fresh5 gramplus splitk6 paired511 single711 moving11 middle5
pooled extended focus lead5 sparse713 stronger newfour advanced sparse7three low57 shortfive
dual smalliso narrow3 joined twin7 smallmix trio loud11 six711 bundle6 twentyten unit71113
early both lone23 spare5 spare7'''.split()
extra='''id r m k exjob sparse dense solo mustsingle mixprime three5cap'''.split()
extra+=['stage4[0]','rem4[0]','stage4[1]','rem4[1]']
ptrs=' << " " << '.join(extra+flags)
code=(src/'search.cpp').read_text().split('int main(',1)[0]+r"""
int main(){
  while(readjob()){
    cout << @PTRS@ << ' ' << (stripe==-1 ? 0:p[stripe]) << ' ' << rare_allowed();
    for(int i=0;i<k;++i)cout << ' ' << lows[i];
    for(int i=0;i<k;++i)cout << ' ' << digit[i];
    cout << '\n';
  }
}
""".replace('@PTRS@',ptrs)
with tempfile.TemporaryDirectory() as t:
    path=Path(t)/'reader.cpp'
    path.write_text(code)
    file=Path(t)/'reader'
    subprocess.run(['g++','-std=c++17','-O0','-I',str(src),str(path),'-o',str(file)],check=True)
    data=''.join(' '.join(map(str,(i,*row)))+'\n' for i,row in cases)
    result=subprocess.run([str(file)],input=data,capture_output=True,check=True,text=True)
    assert not result.stderr
    lines=result.stdout.splitlines()
assert len(lines)==len(cases)
def vec(xs):
    return ','.join(map(str,xs)) or '-'
def emit(*values):print(*values,sep='\t')
head=extra+flags+['stripe','rare_allowed']
emit('job','m','S','packet_indices','sparse','cpp_exponents','cpp_digits','single',
     'stripe','mixed','dyadic_cap','split_hits','flags')
for line,(num,row) in zip(lines,cases):
    vals=list(map(int,line.split()))
    x=census.late77.Profile(row)
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    k=len(S)
    assert len(vals)==len(head)+2*k
    v=dict(zip(head,vals))
    assert (v['id'],v['r'],v['m'],v['k'],v['exjob'])==(num,76,m,k,x.exact)
    def subset(key):return {p for i,p in enumerate(S) if v[key]>>i&1}
    Q=subset('mustsingle')
    assert subset('sparse')==P and prod(subset('dense'))==x.dense
    assert Q<=P and (not v['stripe'] or v['stripe'] in P-Q)
    a,b,*_=x.low
    lo=list(x.low)
    dig=list(x.digit)
    assert not any(v[q] for q in ('trio','smallmix','twentyten','middle5','sparse7three'))
    if v['three5']:
        assert m==3 and k>=4 and a<=3
        if v['three5cap']==4:
            assert S==(2,3,5,7,13) and J=={7:2,13:1} and P=={5} and a==2
            lo[2]=max(lo[2],5)
        else:assert v['three5cap']==8
    if v['single711']:
        assert m==6 and S==(2,3,5,7,11) and J=={5:1,11:1} and P=={7} and E=={6}
        assert a>=17 or b>=11
        lo[3]=max(lo[3],5)
    if v['middle5']:
        assert S==(2,3,5,11,13) and J=={5:1,11:1,13:1} and m==2 and b>=3
        lo[0]=max(lo[0],6)
    if v['twin7'] and not x.exact:
        assert m==2 and S in ((2,3,7,11),(2,3,7,13)) and J=={7:1,S[-1]:1}
        lo[0]=max(lo[0],4)
    if v['dual']:
        assert P==set(S[2:]) and E=={6} and not x.exact
        assert (m,S) in ((4,(2,3,5,7)),(6,(2,3,5,11)))
        if m==6:
            assert tuple(dig[2:])==(1,1)
            dig[2]=2
        assert Q=={p for p,d in zip(S,dig) if p in P and d==1}
    progression=tuple(v[z] for z in extra[-4:])
    if progression!=(1,0,1,0):
        assert m==4 and k>=5 and E=={6} and x.dense==1
        candidates=[]
        for j,masks,z in power477.rows:
            if j!=J or {q for q,A,c in masks}!=P or progression!=z:continue
            if all(release.bound(x,q)<=A or q in Q or q==11 and v['stripe']==11 for q,A,c in masks):
                candidates.append(masks)
        assert candidates,(num,S,J,P,Q,x.digit,progression)
        for i,(step,rem) in enumerate(zip(progression[::2],progression[1::2])):
            lo[i]+=(rem-lo[i])%step
    assert vals[-2*k:-k]==lo and vals[-k:]==dig,(num,x.row,lo,dig,vals[-2*k:])
    if x.exact:
        assert lo==list(x.low) and dig==list(x.digit)
    if Q:
        assert not x.exact and all(dig[S.index(p)]==1 for p in Q)
        if m==0:
            assert S==(2,3,5,7) and J=={7:1} and Q==P=={5}
        elif m==4 and not v['dual']:
            assert release.isolated(x)
            for p in Q:
                if p==7 and S==(2,3,5,7,13) and J=={5:1} and P=={7,13}:
                    assert max(a,b)>=120
                elif p==5 and S==(2,3,5,7,13) and J=={7:1,13:1} and P=={5}:
                    assert v['narrow5'] and x.digit[2]==1
                else:
                    assert release.bound(x,p)==1,(x.row,p)
        elif m==6 and not v['dual']:
            import six77
            assert E=={6} and x.dense==1 and S[:2]==(2,3)
            rules=[(p,q,A) for p,q,j,f,A,u,z in six77.entries() if j==J
                   and {p,q}-{0}==P and dig[S.index(p)]>=f and (a>=u or b>=z)]
            assert rules,(num,x.row,Q)
            for w in Q:
                assert any(w==q or w==p and A==1 for p,q,A in rules) or (
                    P=={5,13} and w==5 and v['sparse713'] and J.get(7))
        else:assert v['dual']
    if v['splitk6']:
        assert k==6 and m==6 and E=={6} and v['rare_allowed']
        assert (J,P) in (({5:1,11:1},{7,13}),({5:1,13:1},{7,11}),
            ({5:1,7:2},{11,17}),({5:1,7:2},{11,19}),({5:1,7:2},{13,17}))
    if v['lead5']:
        assert S==(2,3,5,7,11) and 5 in P and J.get(7) in (1,2)
        assert J.get(11)==1 or m==6 and Q=={11} and J=={7:2}
    z=v['stripe']
    if z and not v['dual']:
        assert dig[S.index(z)]==2
        if m in (1,2):assert z==5 and v['shortfive'] and v['low57']
        elif m==4:
            assert S==(2,3,5,7,11) and z in (5,11) and E=={6}
            assert max(a,b)>=33
        else:
            assert m==6 and ((z==7 and v['moving11']) or (z==5 and P=={5,13} and Q=={13}))
    if v['paired511']:assert m==6 and P=={5,11} and J=={7:1} and E=={6}
    if v['moving11']:assert J.get(11)==2 and m in (4,6)
    if v['smalliso']:assert a in (2,3) and S in ((2,3,5,7),(2,3,5,11),(2,3,5,13))
    if v['rare_allowed']:assert m==6 and (k in (4,5) or v['splitk6'])
    if v['loud11']:assert m<=2 and J=={5:1,7:1,11:2}
    if v['gramplus']:assert k in (4,5,6) and m==6 and not any(e%2 for e in E) and x.dense==1
    if v['bundle6']:assert k==6 and m==4 and J.get(5)==1 and S[:5]==(2,3,5,7,11) and S[-1] in (13,17)
    emit(num,m,vec(S),vec(J.get(p,0) for p in S),vec(sorted(P)),vec(lo),vec(dig),
         vec(sorted(Q)),v['stripe'],v['mixprime'],v['three5cap'] if v['three5'] else 0,
         v['rare_allowed'],vec(f for f in flags if v[f]))
