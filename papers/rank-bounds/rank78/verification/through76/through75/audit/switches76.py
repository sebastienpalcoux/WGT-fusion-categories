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
import census
from contextlib import redirect_stdout
import io
with redirect_stdout(io.StringIO()):
    groups,cases=census.late76.separate(list(census.jobs()))
assert len(cases)==2012
flags='''three5 fresh5 gramplus splitk6 paired511 single711 moving11 middle5
pooled extended focus lead5 sparse713 stronger newfour advanced sparse7three low57 shortfive
dual smalliso narrow3 joined twin7 smallmix trio loud11 six711 bundle6 twentyten unit71113
both lone23 spare5 spare7'''.split()
extra='''id r m k exjob sparse dense solo mustsingle mixprime three5cap'''.split()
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
    x=census.late76.Profile(row)
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    k=len(S)
    assert len(vals)==len(head)+2*k
    v=dict(zip(head,vals))
    assert (v['id'],v['r'],v['m'],v['k'],v['exjob'])==(num,75,m,k,x.exact)
    def subset(key):return {p for i,p in enumerate(S) if v[key]>>i&1}
    Q=subset('mustsingle')
    assert subset('sparse')==P and prod(subset('dense'))==x.dense
    assert Q<=P and (not v['stripe'] or v['stripe'] in P-Q)
    a,b,*_=x.low
    lo=list(x.low)
    dig=list(x.digit)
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
    assert vals[-2*k:-k]==lo and vals[-k:]==dig
    if x.exact:
        assert lo==list(x.low) and dig==list(x.digit)
    if v['splitk6']:
        assert m==6 and (J,P) in (({5:1,11:1},{7,13}),({5:1,7:2},{11,17}))
        assert k==6 and S[:2]==(2,3) and E<={6} and v['rare_allowed']
    assert not v['twentyten']
    if Q:
        assert not x.exact
        for p in Q:assert dig[S.index(p)]==1
        if m==0:
            assert S==(2,3,5,7) and J=={7:1} and Q==P=={5}
        elif m==4 and not v['dual']:
            assert Q==P and J.get(5)==1
            if k==5:
                assert S==(2,3,5,7,13) and Q=={7,13}
                assert max(a,b)>=82 and (a>=8 or lo[3]>=7)
            else:
                assert k==6 and S[:5]==(2,3,5,7,11) and S[-1] in (13,17)
                if Q=={7}:assert S[-1]==13 and J=={5:1,11:1,13:1} and b>=11 and max(a,b)>=110
                elif Q=={17}:assert J=={5:1,7:1,11:1}
                else:assert Q==set(S[-2:]) and J in ({5:1,7:1},{5:1,7:2})
        elif m==6 and not v['dual']:
            assert E<={6} and x.dense==1 and S[:2]==(2,3)
            pairs=[
              ({5:1},{11,13},{11,13}),({5:1},{7,17},{7,17}),
              ({5:1},{7,13},{13}),({7:2,13:1},{11},{11}),
              ({7:2,11:1},{5,13},{5,13}),({5:1,11:1},{7,13},{7,13}),
              ({5:1,11:1,17:1},{7},{7}),({5:1,7:2},{11,19},{11,19}),
              ({5:1,7:2},{13,17},{13,17})]
            for j in (1,2):
                pairs.append(({7:j},{5,13},{5,13}))
                pairs.append(({5:1,7:j},{11,17},{11,17}))
            assert (J,P,Q) in pairs
            if P=={5,13} and len(J)==1:
                assert a>=4 and max(a,b)>=112
                if J[7]==2:assert lo[2]>=9 and lo[4]>=7
            if P=={7,13} and J=={5:1}:assert dig[3]>=2
        else:assert v['dual']
    if v['mixprime']==5:
        assert m==4 and S==(2,3,5,7,11) and J=={7:1,11:1} and x.neighbours(5)=={2}
        assert lo[2]>=3
        if x.exact:assert (a,b,lo[2]) in ((3,11,3),(13,21,3))
        else:assert max(a,b)>=22
    elif v['mixprime']:
        assert v['mixprime']==7 and m==4 and S==(2,3,5,7) and J=={5:1} and E=={6,14}
        assert a in (2,3) and b>=(29 if a==2 else 24) and lo[3]>=3
    if v['stripe'] and not v['dual']:
        s=v['stripe']
        if s==5 and m<4:
            assert S==(2,3,5,7) and J=={7:1} and P=={5} and m in (1,2)
        else:
            assert E=={6} and S==(2,3,5,7,11) and P=={s}
            if m==4:
                if s==5:assert J=={7:1,11:1} and (a>=42 or b>=33)
                else:assert s==11 and J=={5:1,7:1} and (a>=61 or b>=51)
            else:assert m==6 and s==7 and J=={5:1,11:2} and dig[3]>=2
    if v['paired511']:assert m==6 and P=={5,11} and J in ({7:1},{7:2}) and E=={6}
    if v['moving11']:assert m==6 and P=={7} and J=={5:1,11:2} and E=={6}
    if v['smallmix']:assert v['mixprime']==7
    if v['smalliso'] or v['narrow3']:assert a in (2,3) and S==(2,3,5,7)
    if v['rare_allowed']:assert m==6 and (k in (4,5) or v['splitk6'])
    if v['loud11']:assert m<=2
    if v['gramplus']:assert k in (4,5,6) and m==6 and not any(e%2 for e in E) and x.dense==1
    if v['bundle6']:assert k==6 and m==4 and J.get(5)==1 and S[:5]==(2,3,5,7,11) and S[-1] in (13,17)
    emit(num,m,vec(S),vec(J.get(p,0) for p in S),vec(sorted(P)),vec(lo),vec(dig),
         vec(sorted(Q)),v['stripe'],v['mixprime'],v['three5cap'] if v['three5'] else 0,
         v['rare_allowed'],vec(f for f in flags if v[f]))

