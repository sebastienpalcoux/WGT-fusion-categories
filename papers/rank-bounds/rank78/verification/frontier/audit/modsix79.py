"""Check every prefix version of the two sparse congruences for six fours.

The C++ calculation of step and goal is extracted verbatim. Compute
all solutions independently by indexing the two exponent periods
against the signed residue vector at the packet and sparse primes.
"""
from pathlib import Path
from collections import defaultdict
from math import lcm,prod
from itertools import product
from tempfile import TemporaryDirectory
import subprocess,sys
assert __debug__ and len(sys.argv)==2
src=Path(sys.argv[1]).resolve()
text=(src/'search.cpp').read_text()
start=text.index('if(i<2 && crt6) {')
stop=text.index('part=max(part,t.mx[i]);',start)
head='''
#include <iostream>
using namespace std;
int main() {
  int crt6,i,p[5],j[5],stage4[2],rem4[2];
  struct S{int pstart[5];}t;
  while(cin >> crt6) {
    for(int x=0;x<5;++x) cin >> p[x] >> j[x] >> t.pstart[x];
    stage4[0]=(crt6==8?6:2); stage4[1]=2;
    rem4[0]=0; rem4[1]=crt6>=7;
    for(i=0;i<2;++i) {
'''
tail='''
           cout << step << ' ' << goal << ' ';
        }
    }
    cout << endl;
  }
}
'''
def period(p,Q):
    T=1
    while any(pow(p,2*T,q)!=1 for q in Q if p!=q):T+=1
    return T

def make(case,P,Q,J):
    S=sorted([P]+([Q] if Q else [])+list(J))
    L=lcm(*(u-1 for u in S))
    U=period(P,S)
    V=period(Q,S) if Q else 1
    table=defaultdict(list)
    for a,b in product(range(L),repeat=2):
        t=2**a*3**b
        for s in (1,-1):table[tuple(t*s%p for p in S)].append((a,b))
    records=defaultdict(set)
    count=0
    for h,w in product(range(U),range(V)):
        C={P:P**(1+2*h),**({Q:Q**(1+2*w)} if Q else {}),**{p:p for p in J}}
        B=prod(C.values())
        sig=tuple(pow(B//C[p]*J.get(p,1),-1,p) for p in S)
        for a,b in table[sig]:
            count+=1
            for x,y in ((h,w),(h,None),(None,w),(None,None)):
                records[x,y].add((a,b))
    assert count==(36,12,12,1728,1728,576,900,60)[case-1]

    def levels(p):
        yield None
        if p:
            h=1
            while p**(h+1)<=300000000:
                yield h
                h+=1
    for h,w in product(levels(P),levels(Q)):
        pos=(h%U if h is not None else None,w%V if w is not None else None)
        if not records[pos]:continue
        run={P:P**(h+1) if h else 0,Q:Q**(w+1) if w else 0}
        data=[case]
        for p in (2,3,*S):data.extend((p,J.get(p,0),run.get(p,0)))
        yield data,L,records[pos]

families=((5,7,{13:1}),(5,13,{7:1}),(5,13,{7:2}),(5,17,{7:1}),
          (5,17,{7:2}),(7,17,{5:1}),(11,13,{5:1}),(11,None,{7:2,13:1}))
with TemporaryDirectory() as folder:
    file=Path(folder)/'test.cpp'
    exe=file.with_suffix('')
    file.write_text(head+text[start:stop]+tail)
    subprocess.run(['g++','-std=c++17','-O0','-fsanitize=undefined','-fno-sanitize-recover=all',
                    str(file),'-o',str(exe)],check=True)
    for c,f in enumerate(families,1):
        trials=list(make(c,*f))
        req=''.join(' '.join(map(str,x))+'\n' for x,L,r in trials)
        answers=subprocess.check_output([str(exe)],input=req,text=True).splitlines()
        assert len(answers)==len(trials)>0
        checked=0
        for (x,L,options),line in zip(trials,answers):
            m,u,n,v=map(int,line.split())
            assert L%m==L%n==0 and 0<=u<m and 0<=v<n
            assert all((a-u)%m==0 and (b-v)%n==0 for a,b in options),(c,x,m,u,n,v)
            checked+=len(options)
        print(c,*f,'prefix states',len(trials),'residue pairs',checked)
print('All partial and complete six-fours progression rules passed.')
