"""Cross-check installed m=4 search switches against the rank-78 lemmas.
Usage: python3 -B audit479.py <source-dir> <canonical-manifest>
The manifest has lines '<id> (<rank>,<m>,<k>,...)'.
"""
from pathlib import Path
from collections import Counter
from math import prod
import ast,sys,subprocess,tempfile

def checker(src,work):
    text=(src/'search.cpp').read_text()
    gate=text[text.index('    bool gram4=false;'):text.index('        if(gram4) {')]
    assert gate.count('twopart')==1
    start=text.index('    // At two sparse primes 5,13')
    raised=text[start:text.index('    bool deep5=',start)]
    assert 'fixed713=6;' in raised and 'high713=1;' in raised
    source=text[:text.index('int main(')]
    source+='''int main(){
    K=300;
    while(readjob()) {
        if(!(m==4 && k>=5 && (nq==0 || (nq==1 && p[1]==3 && edges[0]==3)))) continue;
        int twopart=64;
'''+gate+'''
        }
        int pairpart=0,pairlevel=0,fixed713=0,high713=0;
'''+raised+'''
        cout << id << ' ' << sparse << ' ' << int(short4) << ' ' << int(gram4) << ' '
            << int(lead5) << ' ' << stripe << ' ' << mustsingle << ' ' << int(narrow5)
            << ' ' << int(sparse713) << ' ' << int(six711) << ' ' << int(moving11)
            << ' ' << stage4[0] << ' ' << rem4[0] << ' ' << stage4[1] << ' ' << rem4[1]
            << ' ' << lows[0] << ' ' << lows[1] << ' ' << solo << ' ' << fixed713;
        for(int i=2;i<k;i++) cout << ' ' << sparse_floor4[i];
        cout << endl;
    }
}
'''
    (work/'probe.cpp').write_text(source)
    subprocess.run(['g++','-std=c++17','-O0',str(work/'probe.cpp'),'-o',str(work/'probe')],check=True)
    return work/'probe'

def verify(src,manifest):
    sys.path.insert(0,str(src.resolve()))
    import late77, mfour79 as m4, power477, power478, oddbig78
    rows=[(int(i),ast.literal_eval(t)) for line in manifest.read_text().splitlines()
          for i,t in [line.split(' ',1)]]
    samples={i:late77.Profile(t) for i,t in rows if m4.covers(late77.Profile(t))}
    assert len(samples)>0
    with tempfile.TemporaryDirectory() as tmp:
        path=checker(src,Path(tmp))
        def read(rows):
            inp=''.join(str(i)+' '+' '.join(map(str,t))+'\n' for i,t in rows)
            r=subprocess.run([str(path)],input=inp,text=True,capture_output=True,check=True)
            return {z[0]:z[1:] for line in r.stdout.splitlines() for z in [list(map(int,line.split()))]}
        switches=read(rows)
        assert set(switches)==set(samples),(len(switches),len(samples),sorted(set(switches)^set(samples))[:15])
        assert switches==read([(i,samples[i].row) for i in reversed(samples)])
    tally=Counter()
    for i,x in samples.items():
        mask,short,gram,lead,stripe,must,narrow,s713,six,moving,h,a,g,b,A,B,solo,raised,*floors=switches[i]
        S,J,P,E=x.S,x.J,x.sparse,x.edges
        def decode(mask):return {p for j,p in enumerate(S) if mask>>j&1}
        assert decode(mask)==P,(i,x.row,mask)
        assert short==(x.dense==1 and 3 in S)
        if 3 in S: assert decode(solo)==({p for p in P if p!=3}|{p for p,j in J.items() if j%2})
        for p,t in zip(S[2:],floors):
            assert t==(min(300000001,p**((x.low[S.index(p)]+1)//2)) if short and p in P else 1)
        if 3 in S:
            for p in P:
                assert m4.powercap(x,p)<=p*p-3,(i,p,x.row)
                tally['pure-count']+=1
        assert decode(must)<=P
        for p in decode(must):
            assert m4.bound(x,p)<=1 or (m4.split_digit(x)==p and x.digit[S.index(p)]==1)
            tally['single']+=1
        if stripe>=0:
            assert E=={6} and not x.exact and (x.low[0]>=17 or x.low[1]>=11)
            assert (stripe==2 and J=={7:1,11:1} and P=={5} and lead) or (
                stripe==4 and J=={5:1,7:1} and P=={11} and m4.bound(x,11)<=2)
            tally['stripe']+=1
        if s713:
            assert J=={5:1} and P=={7,13} and decode(must)==P
            tally['sparse713']+=1
        if narrow:
            assert J=={7:1,13:1} and P=={5} and m4.bound(x,5)<=3
            if x.digit[2]==1:assert decode(must)=={5}
            tally['narrow']+=1
        if raised:
            assert raised==6 and short and not gram and J=={7:2} and P=={5,13}
            assert E=={6} and not x.exact and A>=60 and B>=38 and max(A,B)>=120
            assert 13 in decode(must)
            assert x.low[2:]==(3,1,3)
            other=[y for y in samples.values() if y.S==x.S and y.J==x.J and y.edges==x.edges
                   and y.digit==x.digit and not y.exact and y.dense==x.dense and
                   y.low[0]<=A and y.low[1]<=B and y.low[2:]==(25,1,15)]
            assert other,(i,x.row,'missing raised companion')
            tally['sixhits51379']+=1
        if gram:
            assert short and len(decode(solo))>=3
            ok=P=={5} and (J=={7:1,11:1} or (J=={7:1,13:1} and m4.bound(x,5)<=3))
            ok|=(P=={11,13} and J in ({5:1,7:1},{5:1,7:2}) and P<=decode(must))
            for p,Q,_,u,v,D in oddbig78.cases:
                if P=={p} and J==Q and (A>=u or B>=v or (A>=40 and B>=26)):
                    assert D**4 < 25*2**A*3**B*p**3*prod(J)
                    ok=True
            assert ok,(i,x.row)
            tally['Gram']+=1
        if six:
            assert J.get(7)==1 and (
                (P=={5} and len(J)==2 and (J.get(11) in (1,2) or J.get(13) in (1,2))) or
                (P=={11} and J=={5:1,7:1}) or
                (P=={17} and J=={5:1,7:1,11:1}) or
                (not P and J in ({7:1,11:1,13:1},{5:1,7:1,11:1,13:2}))
            ),(i,x.row)
            tally['six-signs']+=1
        if moving:
            assert J.get(11)==2
            tally['moving pair']+=1
        if h>1 or g>1:
            matches=[]
            for Q,L,test in power477.rows:
                if Q!=J or {s for s,_,_ in L}!=P:continue
                if all((c==2 and stripe==4) or (c==1 and s in decode(must)) or
                       (c==0 and m4.bound(x,s)<=t) for s,t,c in L):
                    matches.append(test)
            for p,c,Q,test in power478.rows:
                if Q==J and P=={p} and m4.bound(x,p)<=c and test:matches.append(test)
            assert any(H%h==G%g==0 and aa%h==a and bb%g==b for H,aa,G,bb in matches),(i,x.row,matches,switches[i])
            tally['CRT']+=1
        assert (A,B)==tuple(q+(e-q)%d for q,e,d in zip(x.low[:2],(a,b),(h,g))),(i,x.row,A,B,h,a,g,b)
        if x.exact:assert (A,B)==x.low[:2]
    print('checked',len(samples),'of',len(rows),'canonical profiles')
    print('actual C++ switches agree in native and reversed order')
    print(sorted(tally.items()))

if __name__=='__main__':
    verify(Path(sys.argv[1]),Path(sys.argv[2]))
