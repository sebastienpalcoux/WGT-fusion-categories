"""S-unit enumeration of the four signed terms at five on 2357."""
from collections import defaultdict
from functools import lru_cache
from itertools import product,combinations
from math import prod,gcd,lcm
from pathlib import Path
import subprocess,tempfile

SOURCE=r'''
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;
using I = int64_t;
using W = __int128_t;
using Triple = array<int,3>;
using Row = array<Triple,4>;
constexpr I D=138181680, L=2601256998740400, Q=L/D;
constexpr int dimensions[3]={40,39,37};
I powers[3][184];
I monomial(const Triple& t) {
    I u=W(powers[0][t[0]])*powers[1][t[1]]%L;
    return W(u)*powers[2][t[2]]%L;
}
I signed_term(const Triple& t) {
    I u=monomial(t);
    assert(u%5==1 || u%5==4);
    return u%5==4 ? u : L-u;
}
struct Lift { int residue; Triple exponents; };
struct Pair { int residue,i,j,next; };
int count36=0, count180=0;
void refine(const Row& t) {
    ++count36;
    I y=1+4*L;
    int n[4]={};
    Lift opts[4][125];
    for(int h=0;h<4;h++){
        I z=signed_term(t[h]);
        y-=z;
        for(int i=t[h][0];i<184;i+=36)
            for(int j=t[h][1];j<183;j+=36)
                for(int k=t[h][2];k<181;k+=36){
                    if ((t[h][0]<4 && i!=t[h][0]) ||
                        (t[h][1]<3 && j!=t[h][1]) ||
                        (t[h][2]<1 && k!=t[h][2])) continue;
                    Triple r{i,j,k};
                    I a=signed_term(r)+L-z;
                    assert(a%D==0 && n[h]<125);
                    opts[h][n[h]++]={int(a/D%Q),r};
                }
    }
    assert(y%D==0 && n[0]<=25 && n[1]<=25);
    int target=y/D%Q;
    Pair pairs[625];
    int size=0,head[2048];
    fill(head,head+2048,-1);
    for(int i=0;i<n[0];++i)
        for(int j=0;j<n[1];++j){
            int r=(target+2*Q-opts[0][i].residue-opts[1][j].residue)%Q;
            int h=r%2048;
            pairs[size]={r,i,j,head[h]};
            head[h]=size++;
        }
    for(int k=0;k<n[2];++k)
        for(int l=0;l<n[3];++l){
            int r=(opts[2][k].residue+opts[3][l].residue)%Q;
            for(int h=head[r%2048];h!=-1;h=pairs[h].next){
                if(pairs[h].residue!=r)continue;
                ++count180;
                auto [v,i,j,old]=pairs[h];
                Row out{opts[0][i].exponents,opts[1][j].exponents,
                        opts[2][k].exponents,opts[3][l].exponents};
                for(const Triple& T:out)for(int a:T)cout<<a<<' ';
                cout<<'\n';
            }
        }
}
int main() {
    ios::sync_with_stdio(false);
    const int primes[3]={2,3,7};
    for(int i=0;i<3;i++){
        powers[i][0]=1;
        for(int j=1;j<184;j++)powers[i][j]=powers[i][j-1]*primes[i]%L;
    }
    vector<Triple> X,Y,A,Z;
    for(int i=0;i<dimensions[0];i++)
      for(int j=0;j<dimensions[1];j++)
        for(int k=0;k<dimensions[2];k++){
            Triple t{i,j,k};
            int u=monomial(t)%5;
            if(u!=1 && u!=4)continue;
            if(i>=2 && j==0 && k)X.push_back(t);
            if(i==0 && j && k)Y.push_back(t);
            if(i>=2 && j && k==0)A.push_back(t);
            if(i && (j || k) && (i>=2 || (j && k)))Z.push_back(t);
        }
    assert(X.size()==684 && Y.size()==684 && A.size()==722 && Z.size()==28082);
    unordered_map<I,vector<pair<Triple,Triple>>> left;
    for(auto x:X)for(auto y:Y)
        left[(1+2*L-signed_term(x)-signed_term(y))%D].emplace_back(x,y);
    for(auto a:A)for(auto z:Z){
        auto it=left.find((signed_term(a)+signed_term(z))%D);
        if(it==left.end())continue;
        for(auto [x,y]:it->second){
            if((z[1]==0 && z<x) || (z[2]==0 && z<a))continue;
            Row row{x,y,a,z};
            if(z!=x && z!=a) {
                int pos=0;
                for(auto t:row)pos+=(monomial(t)%5==4);
                if(pos!=2)continue;
            }
            refine(row);
        }
    }
    assert(count36==411467 && count180==33007);
}
'''

def modulus(n):
    def val(p):
        t=n
        k=0
        while not t%p:
            k+=1
            t//=p
        return k
    tr={2:val(2)+2,3:val(3)+1,7:val(7)+1}
    L=2**tr[2]*3**tr[3]*7**tr[7]*gcd(2**n-1,3**n-1,7**n-1)
    assert L%5==0 and all((p**(n+tr[p])-p**tr[p])%L==0 for p in tr)
    return L,tr

def first_step(rows,m,n):
    D,old=modulus(m)
    L,tr=modulus(n)
    assert L%D==n%m==0
    W=L//D
    def choices(p,x):
        if x<old[p]:return (x,)
        return range(x,n+tr[p],m)
    pos={p:tuple(pow(p,i,L) for i in range(n+t))for p,t in tr.items()}
    @lru_cache(maxsize=40000)
    def terms(t):
        i,j,k=t
        z=pos[2][i]*pos[3][j]*pos[7][k]%L
        s=1 if z%5==4 else -1
        assert s*z%5==4
        z=s*z%L
        out=[]
        for a,b,c in product(choices(2,i),choices(3,j),choices(7,k)):
            v=s*pos[2][a]*pos[3][b]*pos[7][c]
            assert (v-z)%D==0
            out.append(((v-z)//D%W,(a,b,c)))
        return z,out
    for U in rows:
        (x,X),(y,Y),(a,A),(z,Z)=map(terms,U)
        assert (1-x-y-a-z)%D==0
        target=(1-x-y-a-z)//D%W
        pairs={}
        for u,t in X:
            for v,q in Y:
                pairs.setdefault((target-u-v)%W,[]).append((t,q))
        for u,t in Z:
            for v,q in A:
                for i,j in pairs.get((u+v)%W,()):
                    yield i,j,q,t

def read(path):
    with open(path)as f:
        for line in f:
            c=tuple(map(int,line.split()))
            yield c[:3],c[3:6],c[6:9],c[9:]

def divs(n):
    for d in range(1,n+1):
        if not n%d:yield d

@lru_cache(maxsize=None)
def base(n,p):
    if n==15120:return modulus(n)
    D,old=base(n//p,p)
    tr=dict(old);tr[p]+=1
    d=1
    u=n
    while not u%p:d*=p;u//=p
    M=D*p
    for t in divs(u):
        q=t*d+1
        if all(pow(b,n,q)==1 for b in tr):M=lcm(M,q)
    assert all((pow(b,n+tr[b],M)-pow(b,tr[b],M))%M==0 for b in tr)
    return M,tr

def step(U,m,p):
    n=m*p
    D,old=base(m,p)
    L,tr=base(n,p)
    W=L//D
    def terms(t):
        i,j,k=t
        z=pow(2,i,L)*pow(3,j,L)*pow(7,k,L)%L
        s=1 if z%5==4 else -1
        assert s*z%5==4
        z=s*z%L
        out=[]
        def opts(q,u):
            if u<old[q]:return(u,)
            return range(u,n+tr[q],m)
        P=[[(u,pow(q,u,L))for u in opts(q,u)]for q,u in zip((2,3,7),t)]
        for (a,u),(b,v),(c,w) in product(*P):
            y=s*u*v*w
            assert (y-z)%D==0
            out.append(((y-z)//D%W,(a,b,c)))
        return z,out
    (x,X),(y,Y),(a,A),(z,Z)=map(terms,U)
    assert (1-x-y-a-z)%D==0
    target=(1-x-y-a-z)//D%W
    pairs={}
    for u,t in X:
        for v,q in Y:
            pairs.setdefault((target-u-v)%W,[]).append((t,q))
    for u,t in Z:
        for v,q in A:
            for i,j in pairs.get((u+v)%W,()):
                yield i,j,q,t

def lock(rows,p,limit):
    m=15120
    source={U:[U]for U in rows}
    while base(m,p)[1][p]<=limit:
        new={U:[v for t in s for v in step(t,m,p)]for U,s in source.items()}
        source={U:s for U,s in new.items() if s}
        m*=p
    return m,source

P=(2,3,7)
def value(t):
    x=prod(p**v for p,v in zip(P,t))
    return x if x%5==4 else -x

def exact(rows):
    for p,r in ((3,12),(7,7)):
        m,d=lock(rows,p,r)
        j=P.index(p)
        assert all(all(all(t[j]==u[j]<base(m,p)[1][p]for t,u in zip(v,U))for v in s)for U,s in d.items())
        rows=list(d)
    out=[]
    for U in rows:
        assert all(t[1]<=12 and t[2]<=7 for t in U)
        if any(t[0]>13 for t in U):
            assert all(t[0]>100 or t[0]<=13 for t in U)
            continue
        assert sum(map(value,U))==1
        out.append(U)
    return out

def states(U):
    z=list(map(value,U))
    fixed=[U.count(t)==1 for t in U]
    def mask(j,p):
        X=max(max(t[j]for t in U),2)
        for w in range(1,16):
            a=sum(z[i]for i in range(4)if w>>i&1)-1
            for h in range(X,X+2 if not a else abs(a).bit_length()):
                if a%p**h:break
                if any(t[j]>=h and w>>i&1 for i,t in enumerate(U)):continue
                yield w, (0 if not a and h>X else h)
    opt=[list(mask(i,p))for i,p in enumerate(P)]
    for cases in product(*opt):
        M,H=zip(*cases)
        def valid(i,k):
            if not fixed[i]and not fixed[k]:return True
            q=5*prod(p for p,x in zip(P,M) if x>>i&1 and x>>k&1)
            return 2*gcd(z[i],z[k])>q
        if all(valid(i,k) for i,k in combinations(range(4),2)):
            if all(H)and prod(p**a for p,a in zip(P,H))%5 not in (1,4):continue
            yield M,H


def verify(flags=("-O3",)):
    assert modulus(36)[0]==138181680 and modulus(180)[0]==2601256998740400
    with tempfile.TemporaryDirectory()as tmp:
        src=Path(tmp)/"first.cpp"
        exe=Path(tmp)/"first"
        data=Path(tmp)/"lifted"
        src.write_text(SOURCE)
        subprocess.run(["g++",*flags,"-std=c++17",str(src),"-o",str(exe)],check=True)
        with data.open("w")as f:
            subprocess.run([str(exe)],stdout=f,check=True)
        s=list(read(data))
    assert len(s)==33007
    m=180
    for n,total in [(360,3133),(720,1236),(2160,982),(15120,91)]:
        s=list(first_step(s,m,n))
        assert len(s)==total
        m=n
    s=exact(s)
    assert len(s)==62 and len(set(s))==62
    rows=[(U,M,H)for U in s for M,H in states(U)]
    assert len(rows)==68
    assert all((H[0] or 1+max(t[0]for t in U))>=4 for U,M,H in rows)
    # Seven sparse, using squared centered residues.
    for U,M,H in rows:
        gamma=H[2]
        assert gamma>0 and gamma<=7
        if gamma%2==0:continue
        if M[2]!=sum(1<<i for i,t in enumerate(U)if t[2]<gamma):continue
        if any(t[2]==gamma-1 for t in U):continue
        modulus7=7**gamma
        for digits in product(range(7),repeat=(gamma-1)//2):
            if not digits[0]or sum(digits)>6:continue
            C=sum(v*49**j for j,v in enumerate(digits))
            r=[C*value(t)%modulus7 for t in U]
            assert sum(min(x,modulus7-x)**2 for x in r)>=2*C*modulus7
    # Four fours force 2- and 3-supported and 2- and 7-supported
    # members to be outside P2 because there are odd omissions.
    selected=[(U,M,H)for U,M,H in rows if M[0]&5==0 and (not M[0]&8 or U[3][1] and U[3][2])]
    assert len(selected)==8
    assert {tuple(map(value,U))for U,M,H in selected}=={
        (784,3969,-216,-4536),(784,3969,-1296,-3456)}
    for U,M,(a,b,c) in selected:
        assert M[0]==2 and 4<=a<=7 and c==2
        b=b or max(t[1]for t in U)+1
        assert b>=4
        M0=2**a*3**b*5*7**c
        assert all(M0>=70*abs(value(t))for t in U)
    print("Five quartets on 2357     411467 33007 3133 1236 982 91 62    profiles 68    sparse 0")

if __name__=="__main__":
    verify()
