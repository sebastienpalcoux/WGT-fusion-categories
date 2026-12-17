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
import census, power477, power478, mfour79, crt6r78
from contextlib import redirect_stdout
import io
with redirect_stdout(io.StringIO()):
    groups,cases=census.late79.separate(list(census.jobs()))
assert len(cases)>0
flags='''narrow5 three5 fresh5 gramplus splitk6 paired511 single711 moving11 middle5
pooled extended focus lead5 sparse713 stronger newfour advanced sparse7three low57 shortfive
dual smalliso narrow3 joined twin7 smallmix trio loud11 six711 bundle6 twentyten unit71113
early both lone23 spare5 spare7 short4 wide4 joint78 lowjoint79 low71379'''.split()
extra='''id r m k exjob sparse dense solo mustsingle mixprime three5cap crt6'''.split()
extra+=['lowbound79','exact_six','stage4[0]','rem4[0]','stage4[1]','rem4[1]']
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
    reverse=''.join(s+'\n' for s in reversed(data.splitlines()))
    back=subprocess.run([str(file)],input=reverse,capture_output=True,check=True,text=True)
    assert not back.stderr and lines==back.stdout.splitlines()[::-1]
assert len(lines)==len(cases)
def vec(xs):
    return ','.join(map(str,xs)) or '-'
def emit(*values):print(*values,sep='\t')
head=extra+flags+['stripe','rare_allowed']
emit('job','m','S','packet_indices','sparse','cpp_exponents','cpp_digits','single',
     'stripe','mixed','dyadic_cap','split_hits','flags')
for line,(num,row) in zip(lines,cases):
    vals=list(map(int,line.split()))
    x=census.late79.Profile(row)
    m,S,J,P,E=x.m,x.S,x.J,x.sparse,x.edges
    k=len(S)
    assert len(vals)==len(head)+2*k
    v=dict(zip(head,vals))
    assert (v['id'],v['r'],v['m'],v['k'],v['exjob'])==(num,78,m,k,x.exact)
    def subset(key):return {p for i,p in enumerate(S) if v[key]>>i&1}
    Q=subset('mustsingle')
    assert subset('sparse')==P and prod(subset('dense'))==x.dense
    assert Q<=P and (not v['stripe'] or v['stripe'] in P-Q)
    a,b,*_=x.low
    lo=list(x.low)
    dig=list(map(abs,x.digit))
    assert subset('exact_six')=={q for q,t in zip(S,x.digit) if t<0}
    if v['exact_six']:
        assert P==subset('exact_six') and m==6 and v['gramplus'] and not x.exact
        assert Q=={q for q in P if dig[S.index(q)]==1}
    assert not any(v[q] for q in ('joint78','joined','single711','twin7'))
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
    if S==(2,3,5,7) and m==4 and P=={5,7} and E=={6}:
        assert 25<=num<=33 and not J
        assert tuple(dig[2:]) in {(1,1),(1,2),(2,1),(2,2),(3,1)}
        assert (a,b) in ({(2,2)} if num==25 else {(44,2),(2,80)})
        assert bool(v['dual'])==(sum(dig[2:])<=3)
        if not v['dual']:assert not Q and not v['stripe']
    if v['dual']:
        assert P==set(S[2:]) and (E=={6} or m==6 and not E) and not x.exact
        assert (m,S) in ((4,(2,3,5,7)),(6,(2,3,5,11)),(6,(2,3,5,13)))
        if m==6:
            assert tuple(dig[2:])==(1,1)
            dig[2]=2
        assert Q=={p for p,d in zip(S,dig) if p in P and d==1}
    progression=tuple(v[z] for z in extra[-4:])
    if v['wide4']:
        assert m==4 and k>=5 and E<={2*S[1]}
        if E-{6}:
            # The mask 3 means the first two primes in the row. Here they
            # are 2 and 5. No enhanced cut depends on this raw bit alone.
            assert S[1]==5 and not x.exact
            assert not any(v[f] for f in flags if f not in ('spare7','wide4'))
    if v['short4']:
        assert v['wide4'] and S[1]==3 and x.dense==1
        assert all(mfour79.powercap(x,p)<=p*p-3 for p in P)
    unrounded=False
    if v['lowjoint79']:
        assert m<=3 and S[:4]==(2,3,5,7) and k>=5 and J.get(5)==1 and E=={6} and x.dense==1
        assert v['advanced']
        level=max(a,3*b//2)
        assert v['lowbound79']==5*2**min(26,max(0,(level-7)//4))
        if v['lowbound79']>5:assert 96*(v['lowbound79']//5)**4<max(2**a,3**b)
    else:assert not v['lowbound79']
    if v['low71379']:
        assert E=={6} and a>=118 and b>=26 and not x.exact
        assert m==2 and J=={5:1,13:1} and P=={7} and v['lowjoint79']
        assert progression==(2,0,2,0)
        unrounded=True
    elif v['crt6']:
        c=v['crt6']
        assert m==6 and k==5 and E<={6} and not x.exact and Q==P and 1<=c<=8
        u,z,j=crt6r78.cases[c-1]
        assert j==J and P=={u,z}-{0}
        assert progression==(6 if c==8 else 2,0,2,int(c>=7))
    elif v['exact_six'] and progression!=(1,0,1,0):
        assert k==5 and (tuple(sorted(P)),tuple(sorted(J.items()))) in (
              ((7,13),((5,1),)),((7,),((5,1),(17,1))),((7,19),((5,1),)),
              ((11,),((7,1),(13,1))))
        assert progression==(2,0,2,int(19 in P or 11 in P))
        assert dig[S.index(min(P))]<=(1 if 19 in P or 11 in P else 2)
        unrounded=True
    elif progression!=(1,0,1,0):
        assert m==4 and k>=5 and E=={6} and x.dense==1
        candidates=[]
        table=(*power477.rows,*((t,((p,c,0),),z) for p,c,t,z in power478.rows))
        for j,masks,z in table:
            if j!=J or {q for q,A,c in masks}!=P or progression!=z:continue
            if all(mfour79.bound(x,q)<=A or q in Q or q==11 and v['stripe']==11 for q,A,c in masks):
                candidates.append(masks)
        assert candidates,(num,S,J,P,Q,x.digit,progression)
    if progression!=(1,0,1,0) and not unrounded:
        for i,(step,rem) in enumerate(zip(progression[::2],progression[1::2])):
            lo[i]+=(rem-lo[i])%step
    assert vals[-2*k:-k]==lo and vals[-k:]==dig,(num,x.row,lo,dig,vals[-2*k:])
    if x.exact:
        assert lo==list(x.low) and dig==list(x.digit)
    if Q:
        assert not x.exact and all(dig[S.index(p)]==1 for p in Q)
        if v['lowjoint79']:
            if v['low71379']:assert Q=={7}
            else:
                assert Q==P and k==6 and m<=2 and S==(2,3,5,7,11,13)
                assert J.get(5)==J.get(7)==1 and J.get(11,J.get(13))==1
        elif m==0:
            assert a>=17 or b>=8
            assert S==(2,3,5,7) and J=={7:1} and Q==P=={5}
        elif m==4 and not v['dual']:
            assert mfour79.covers(x)
            for p in Q:
                if p==7 and S==(2,3,5,7,13) and J=={5:1} and P=={7,13}:
                    assert max(a,b)>=120 and mfour79.split_digit(x)==7
                elif p==7 and J in ({5:1,17:1},{5:1,11:1,13:1}):
                    assert mfour79.split_digit(x)==7 and E=={6}
                elif p==5 and S==(2,3,5,7,13) and J=={7:1,13:1} and P=={5}:
                    assert v['narrow5'] and x.digit[2]==1
                else:
                    assert mfour79.bound(x,p)==1,(x.row,p)
        elif m==6:
            assert v['exact_six'] and E<={6} and x.dense==1 and S[:2]==(2,3)
        else:assert v['dual']
    if v['splitk6']:
        assert k==6 and m==6 and E<={6} and v['rare_allowed']
        assert (J,P) in (({5:1,11:1},{7,13}),({5:1,13:1},{7,11}),
            ({5:1,7:2},{11,17}),({5:1,7:2},{11,19}),({5:1,7:2},{13,17}))
    if v['lead5']:
        assert S==(2,3,5,7,11) and 5 in P and J.get(7) in (1,2)
        assert J.get(11)==1 or m==6 and P=={5,11} and J.get(7) in (1,2) and v['exact_six']
    z=v['stripe']
    if z and not v['dual']:
        assert dig[S.index(z)]==2
        if m in (1,2):assert z==5 and v['shortfive'] and v['low57']
        elif m==4:
            assert S==(2,3,5,7,11) and z in (5,11) and E=={6}
            assert a>=17 or b>=11
        else:
            assert m==6 and ((z==7 and v['moving11']) or (z==5 and P=={5,13} and Q=={13}))
    if v['paired511']:assert m==6 and P=={5,11} and J.get(7) in (1,2) and E<={6} and dig[2]==2
    if v['moving11']:assert J.get(11)==2 and m in (4,6)
    if v['smalliso']:assert a in (2,3) and S in ((2,3,5,7),(2,3,5,11),(2,3,5,13))
    if v['rare_allowed']:assert m==6 and (k in (4,5) or v['splitk6'])
    if v['loud11']:assert m<=2 and J=={5:1,7:1,11:2}
    if v['gramplus']:assert k in (4,5,6) and m==6 and not any(e%2 for e in E) and x.dense==1
    if v['bundle6']:assert k==6 and m==4 and J.get(5)==1 and S[:5]==(2,3,5,7,11) and S[-1] in (13,17)
    if v['low57']:
        assert S==(2,3,5,7) and J=={7:1} and m<=3 and P=={5}
        assert bool(v['shortfive'])==(dig[2]==2)
        assert (5 in Q)==(not m and (a>=17 or b>=8))
    if v['fresh5']:
        assert S[1]==3
        if k==4:
            assert m==4 and E=={6} and S[2]==5 and (
                 S[3]==7 and P in ({5,7},{5}) or S[3]==11 and P in ({5},{11}))
        if k>=6:
            assert v['lowjoint79'] and m<=3 and k==6
    if v['joined']:
        assert m<=2 and k==4 and S[:3]==(2,3,7) and S[3] in (11,13)
        assert J.get(7)==1 and S[3] in J
    if v['newfour']:
        assert S[1]==3 and (k==4 and m in (4,6) or v['low57'] and m>=2)
    if v['early']:assert k>=4
    emit(num,m,vec(S),vec(J.get(p,0) for p in S),vec(sorted(P)),vec(lo),vec(dig),
         vec(sorted(Q)),v['stripe'],v['mixprime'],v['three5cap'] if v['three5'] else 0,
         v['rare_allowed'],vec(f for f in flags if v[f]))
