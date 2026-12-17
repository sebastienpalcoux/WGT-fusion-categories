// Auxiliary program for the orbit searches.  Compile with g++ -O3 -std=c++20.
// Inputs and outputs are decimal integers separated by whitespace.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>


namespace rows {
constexpr unsigned PARTS = 64;
unsigned part_index = PARTS;

using namespace std;
using longint = long long;
// A row type and its total multiplicity before separating i,j,v.
struct row {int a,k,u,m;};
struct side {
    int kk=0,ka=0,aa=0,au=0,ku=0,uu=0,odd=0,lim=0,K=0,U=0,m=0,cross=0,w[3]={},lax[3]={},oddw[3]={};
    vector<row> rows;
};
int cap(int m,int k){return (36-m*k*k)/9;}
int signA,baseX=1,base24=2;
int m0(int a,int k){
    return !a?1:(abs(a)==2 && (a-signA*k)%3==0 ? base24:baseX);
}
vector<row> options(bool y){
    vector<row> r;
    for(int d:{0,2,4,8,16})if((d==0)==y)
      for(int k:{1,2,4,5}){
        int a=((d-signA*k)%3==0?d:-d);
        a=(a+22)%5-2;
        int m=m0(a,k);
        int li=2*(cap(m,k)-k%2);
        for(int u=-li;u<=li;u++)if((u-2*a+k)%5==0)r.push_back({a,k,u,m});
      }
    return r;
}
vector<side> ys[36];
longint ny,nx,np;
bool output=true;
struct rr {int a,k,i,j,v,m;};
using rows10=vector<rr>;
longint nxraw,nysig,ncomb,npsd,nper,ngram;
struct gram {
    int x[4][4]={};
    int w[4]={};
    int b[4]={};
};
struct profile {
    rows10 rows;
    int C=0,I=0,J=0,rem=0,adj[4]={},sup=0;
    gram g;
};
using Key=tuple<int,int,int>;
using Bucket=map<Key,vector<profile>>;
map<vector<int>,Bucket> ycache;
int step(int a,int k,int i,int j){
    if(baseX==1)return m0(a,k);
    return lcm(m0(a,k), lcm(baseX/gcd(baseX,i),gcd(baseX,base24)/gcd(gcd(baseX,base24),j)));
}
int keymod(int v){return (v%4+4)%4;}
// Split each total among the admissible triples with i+2j=u.
void split(bool y,const side& side,int mask,int row,int first,int cnt,profile& p,Bucket& out){
    if(row==(int)side.rows.size()){
        if(true){
            if(y)nysig++;else nxraw++;
            out[Key(y?p.I:p.C,y?keymod(p.rem):p.I+p.J,0)].push_back(p);
        }
        return;
    }
    auto [a,k,u,m]=side.rows[row];
    int t=abs(a)?abs(a):3;
    int sg=a<0?-1:1;
    if(!cnt)cnt=m;
    for(int key=first;key<49;key++){
        int j=key/7-3,v=key%7-3,i=u-2*j;
        if((v-k)%2 || (i&&!(mask&1)) || (j&&!(mask&2)))continue;
        int g=step(a,k,i,j);
        if(abs(i)+abs(j)+abs(v)>cap(g,k))continue;
        int c0=t==1?sg*j:t==2?-sg*i:0;
        int i0=t==1?sg*v:t==3?i:0;
        int j0=t==2?sg*v:t==3?j:0;
        int rem0=t==3?18-6*k-9*v:0;
        for(int n=g;n<=cnt;n+=g){
            p.C+=n*c0;p.I+=n*i0;p.J+=n*j0;p.rem+=n*rem0;
            p.rows.push_back({a,k,i,j,v,n});
            p.g.w[t]+=n;
            p.adj[1]+=n*abs(i);p.adj[2]+=n*abs(j);p.adj[3]+=n*abs(v);
            int spare=2*n*((cap(g,k)-abs(i)-abs(j)-abs(v))/2);
            p.sup+=spare;
            p.g.b[t]+=n*k*sg;
            int z[4]={k,3*i,3*j,3*v};
            for(int l=0;l<=3;l++)for(int h=l;h<=3;h++)p.g.x[l][h]+=n*z[l]*z[h];
            if(cnt==n)split(y,side,mask,row+1,0,0,p,out);
            else split(y,side,mask,row,key+1,cnt-n,p,out);
            for(int l=0;l<=3;l++)for(int h=l;h<=3;h++)p.g.x[l][h]-=n*z[l]*z[h];
            p.g.w[t]-=n;
            p.adj[1]-=n*abs(i);p.adj[2]-=n*abs(j);p.adj[3]-=n*abs(v);p.sup-=spare;
            p.g.b[t]-=n*k*sg;
            p.rows.pop_back();
            p.C-=n*c0;p.I-=n*i0;p.J-=n*j0;p.rem-=n*rem0;
        }
    }
}
Bucket tmp;
int xmask=0;
void beginx(const side& x){
    tmp.clear();xmask=0;
    for(auto r:x.rows)xmask|=abs(r.a);
}
// Principal minors of the residual Gram matrix on the four inputs.
bool psd4(int A,const profile& X,const profile& Y){
    longint a[4][4]={}, b[4]={A-9};
    for(int i=1;i<=3;i++)b[i]=3*(X.g.b[i]+Y.g.b[i]);
    for(int i=0;i<=3;i++){
        for(int j=i;j<=3;j++){
            int w=i?X.g.w[i]+Y.g.w[i]:1;
            a[j][i]=a[i][j]=(i==j?324*w:0)-b[i]*b[j]-9*(X.g.x[i][j]+Y.g.x[i][j]);
        }
        if(a[i][i]<0)return false;
        for(int j=0;j<i;j++){
            if(a[i][i]*a[j][j]<a[i][j]*a[i][j])return false;
            for(int k=0;k<j;k++){
                if(a[i][i]*(a[j][j]*a[k][k]-a[j][k]*a[j][k])-a[i][j]*(a[i][j]*a[k][k]-a[i][k]*a[j][k])+a[i][k]*(a[i][j]*a[j][k]-a[i][k]*a[j][j])<0)return false;
            }
        }
    }
    longint det=0;
    for(int i=0;i<4;i++){
        int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;
        longint v=a[1][j]*(a[2][k]*a[3][l]-a[2][l]*a[3][k])-a[1][k]*(a[2][j]*a[3][l]-a[2][l]*a[3][j])+a[1][l]*(a[2][j]*a[3][k]-a[2][k]*a[3][j]);
        det+=a[0][i]*v*(i%2?-1:1);
    }
    return det>=0;
}
bool filled=false;

using Pool = map<int,map<int,vector<profile>>>;
map<vector<int>,Pool> cache_[3];
long long cached[3],eqpairs;
int maxpairs;
vector<int> index_(int mask,const side&s){
    vector<int> key{mask};
    for(auto r:s.rows)key.insert(key.end(),{r.a,r.k,r.u,r.m});
    return key;
}
const Pool& getpool(int k,int mask,const side&s){
    if(cached[k]>150000){
        cache_[k].clear();cached[k]=0;
    }
    auto [it,added]=cache_[k].try_emplace(index_(mask,s));
    if(added){
        Bucket raw;
        profile p;
        split(k==0,s,mask,0,0,0,p,raw);
        auto& Z=it->second;
        for(auto& [idx,values]:raw){
            auto [i,j,l]=idx;
            cached[k]+=values.size();
            Z[i][j]=move(values);
        }
    }
    return it->second;
}
const Pool *f_1,*f_2;
void fillx(const side&x){
    if(!filled){
        filled=true;
        side a,b;
        xmask=0;
        for(auto r:x.rows){
            xmask|=abs(r.a);
            (abs(r.a)==1?a:b).rows.push_back(r);
        }
        f_1=&getpool(1,xmask,a);
        f_2=&getpool(2,xmask,b);
    }
}
inline gram combine(const gram&a,const gram&b){
    gram t;
    for(int i=0;i<4;i++){
        t.w[i]=a.w[i]+b.w[i];
        t.b[i]=a.b[i]+b.b[i];
        for(int j=i;j<4;j++)t.x[i][j]=a.x[i][j]+b.x[i][j];
    }
    return t;
}
// Join the two absolute values of a on X and then join Y.
// Bucket keys enforce the three symmetry equations and the mod-four test.
void full(int A,const side&x,const side&y){
    fillx(x);
    auto& Y=getpool(0,xmask,y);
    int max3=36*y.m-y.K*y.K;
    int max1=36*x.w[1],max2=36*x.w[2];
    for(auto& [I,ys]:Y){
        auto yi=ys.find(keymod(A-27)); if(yi==ys.end())continue;
        int J=(y.U-I)/2;
        if(2*J+I!=y.U)continue;
        if(abs(I)>x.lax[1]||abs(J)>x.lax[2])continue;
        int yu1=0,yu2=0,yl1=10000,yl2=10000;
        for(auto& z:yi->second){
            yu1=max(yu1,z.adj[1]+z.sup);yu2=max(yu2,z.adj[2]+z.sup);
            yl1=min(yl1,z.adj[1]);yl2=min(yl2,z.adj[2]);
        }
        if(yu1<x.oddw[1]||yu2<x.oddw[2]||yl1>x.lax[1]||yl2>x.lax[2])continue;
        for(auto& [C,sign1]:*f_1){
            auto li=sign1.find(I); if(li==sign1.end())continue;
            auto c2=f_2->find(-C);if(c2==f_2->end())continue;
            auto ri=c2->second.find(J);if(ri==c2->second.end())continue;
            eqpairs+=(long long)li->second.size()*ri->second.size();
            for(auto& p:li->second){
                if(p.adj[3]>yu1||p.adj[3]+p.sup<yl1)continue;
                if(p.g.x[1][1]+p.g.b[1]*p.g.b[1]>max1 || p.g.x[2][2]>max2)continue;
                if(p.g.x[3][3]+9*(x.oddw[2]+y.odd)>max3)continue;
                for(auto& q:ri->second){
                int d=p.adj[2]-q.adj[1];
                int pleft=p.sup+min(0,d),qleft=q.sup-max(0,d);
                if(pleft<0||qleft<0)continue;
                if(q.adj[3]>yu2||q.adj[3]+qleft<yl2||p.adj[3]+pleft<yl1)continue;
                if(p.g.x[3][3]+q.g.x[3][3]+9*y.odd>max3)continue;
                if(p.g.x[1][1]+q.g.x[1][1]+p.g.b[1]*p.g.b[1]>max1 ||
                   p.g.x[2][2]+q.g.x[2][2]+q.g.b[2]*q.g.b[2]>max2)continue;
                profile X;
                X.g=combine(p.g,q.g);
                for(auto& y:yi->second){
                    if(p.adj[3]+pleft<y.adj[1]||q.adj[3]+qleft<y.adj[2]||
                       max(0,p.adj[3]-y.adj[1])+max(0,q.adj[3]-y.adj[2])>y.sup)continue;
                    ncomb++;
                    if(!psd4(A,X,y))continue;
                    npsd++;
                    if(output){
                        printf("%d %zu %zu",A,p.rows.size()+q.rows.size(),y.rows.size());
                        for(const profile* f:{&p,&q,&y})for(auto r:f->rows)printf(" %d %d %d %d %d %d",r.a,r.k,r.i,r.j,r.v,r.m);
                        putchar('\n');
                    }
                }
            }
        }
    }}
}

void merge(const side& x){
    nx++;filled=false;
    int rem=27-72*x.ka+1296*(2*x.aa-x.au);
    int r0=36*x.aa-x.ka*x.ka-9*x.uu;
    if(r0<0)return;
    for(int A=(rem+8+2500000)%25-8;A<=26;A+=25){
        if((A-signA)%3)continue;
        int h=A-9;
        int q0=324-h*h-9*x.kk;
        int budget=q0/9;
        for(int cost=(x.odd+1)/2;cost<=budget;cost++)
          for(const auto& y:ys[cost]){
            if(y.cross<x.odd||36*y.m-y.K*y.K<9*(x.odd+y.odd))continue;
            if((A+y.K)%2==0||(x.ka-y.U)%2||abs(y.U)>x.lim)continue;
            int q=q0-9*cost;
            int r=r0-9*y.uu;
            int u=h*x.ka+9*(x.ku+y.ku);
            if(q*r<u*u)continue;
            np++;if(np%10000==0)fprintf(stderr,"%lld pairs, %lld x, %lld eq, %lld tested %lld profiles\n",np,nx,eqpairs,ncomb,npsd);
            full(A,x,y);
          }
    }
}
void gen(bool y,side p,int pos,const vector<row>& opts){
    if(!p.rows.empty()){
        if(y){ny++;ys[p.kk].push_back(p);}
        // Count prefixes of X only, in the original enumeration order.
// Every worker visits every such prefix of lengths 1, 2, 3.
// Work below a prefix of length 3 stays with that prefix.
// The sign loop continues the same ordinal counter.
else {
    static unsigned long long ordinal = 0;
    bool own = p.rows.size() > 3 || ordinal++ % PARTS == part_index;
    if (own) merge(p);
    else if (p.rows.size() == 3) return;
}

    }
    for(int i=pos;i<(int)opts.size();i++){
        auto [a,k,u,m]=opts[i];
        side q=p;
        q.rows.push_back(opts[i]);
        for(int n=m;q.kk+m*k*k<=35;n+=m){
            q.rows.back().m=n;
            q.kk+=m*k*k;q.ka+=m*k*a;q.aa+=m*a*a;q.au+=m*a*u;
            q.ku+=m*k*u;q.uu+=m*u*u;q.odd+=m*(k%2);
            q.lim+=m*abs(a)*(cap(m,k)-(abs(u)+1)/2);
            q.K+=m*k;q.U+=m*u;
            q.m+=m;q.cross+=m*(cap(m,k)-k%2);q.w[abs(a)]+=m;
            q.oddw[abs(a)]+=m*(k%2);
            q.lax[abs(a)]+=m*(cap(m,k)-(abs(u)+1)/2);
            if(!y&&q.odd>2*(35-q.kk))break;
            gen(y,q,i+1,opts);
        }
    }
}
int enumerate_profiles(bool even) {
    baseX = 1;
    base24 = 2;
    for(signA=-1;signA<=1;signA+=2){
        for(auto& v:ys)v.clear();
        ny=nx=np=0;eqpairs=0;nxraw=nysig=ncomb=npsd=0;ycache.clear();for(auto& v:cache_)v.clear();
        if(!even)gen(true,side{},0,options(true));else ys[0].push_back(side());
        auto opt=options(false);
        if(even)erase_if(opt,[](row r){return r.k%2;});
        gen(false,side{},0,opt);
        fprintf(stderr,"sign %d generated y=%lld x=%lld pairs=%lld\n",signA,ny,nx,np);fprintf(stderr,"xraw=%lld yraw=%lld tested=%lld profiles=%lld\n",nxraw,nysig,ncomb,npsd);
    }
    return ferror(stdout) ? 1 : 0;
}
}

#include <cmath>
#include <iostream>
#include <sstream>

namespace graph {
using namespace std;
using I=__int128;
using ll=long long;
constexpr int N=37;
int A,n,H[N][N],r[N],need[N][3],agg[4][N+1];
ll nodes=0,lists=0,ans=0,checks=0;
struct row {
    int a,k,i,j,v,m;
    int cap()const{return (36-m*k*k)/9;}
    int color()const{return a?abs(a)-1:2;}
    int sg()const{return a<0?-1:1;}
    int lack()const{return cap()-abs(i)-abs(j)-abs(v);}
    bool operator==(const row& b)const=default;
} S[N];
int vec[N+4][N+1],img[N+4][N+1],weight[N+1];
ll mat[N+4][N+4];
// Bilinear form 324 I - (T-9 I)^2 restricted to known rows.
ll dot(int u,int v){
    ll z=0;
    for(int j=0;j<=n;j++)z+=weight[j]*(324*vec[u][j]*vec[v][j]-img[u][j]*img[v][j]);
    return z;
}
template<typename Z> bool psd(int m){
    Z W[N+4][N+4];
    for(int i=0;i<m;i++)for(int j=i;j<m;j++)W[i][j]=mat[i][j];
    Z last=1;
    for(int i=0;i<m;i++){
        Z p=W[i][i];
        if(p<0)return false;
        if(p==0){for(int j=i+1;j<m;j++)if(W[i][j]!=0)return false;continue;}
        if constexpr(is_same_v<Z,I>){
            bool bad=false;
            for(int j=i;j<m;j++)if(W[j][j]>(I(1)<<61)||W[j][j]<0)bad=true;
            if(bad)return true;
        }
        for(int j=i+1;j<m;j++){
            if(W[j][j]<0)return false;
            if constexpr(is_same_v<Z,I>){if(W[i][j]>(I(1)<<61)||W[i][j]<-(I(1)<<61))return true;}
            W[j][j]=(W[j][j]*p-W[i][j]*W[i][j])/last;
            if(W[j][j]<0)return false;
            for(int k=j+1;k<m;k++){
                if constexpr(is_same_v<Z,I>){if(W[j][k]>(I(1)<<61)||W[j][k]<-(I(1)<<61)||W[i][k]>(I(1)<<61)||W[i][k]<-(I(1)<<61))return true;}
                W[j][k]=(W[j][k]*p-W[i][j]*W[i][k])/last;
            }
        }
        last=p;
    }
    return true;
}

namespace gram {
// Exact necessary Gram tests for the two complementary sectors.
// An inconclusive test keeps the graph. Run without -DNDEBUG.




using namespace std;
using LL=long long;
using Wide=__int128_t;
constexpr int N=41;
constexpr LL bound=1LL<<45;
struct Atom{
    int m;
    array<int,N> c;
};
int n,A;
int a[N],k[N],m[N],eps[N],B[N][N],R[N][N],order[N],Z[N][N];
LL S[N][N],D[N],offset[N][N];
vector<Atom> atoms;
int c[N];
bool stopped=false;
LL visits,calls,limits=0;
LL tests=0,raw=0,retained=0;
int sqrti(int x){
    int k=0;while((k+1)*(k+1)<=x)k++;return k;
}
int sign3(int x){x=(x+30000)%3;return x==2?-1:x;}
// Gram in coordinates l, (c_i-3 eps_i l)/9. Fraction-free elimination.
bool reduced(){
    for(int i=0;i<n;i++){
        int b=order[i];
        for(int j=i;j<n;j++){
            int t=order[j];
            LL x=R[b][t]-3*eps[b]*R[0][t]-3*eps[t]*R[b][0]+9*eps[b]*eps[t]*R[0][0];
            int q=(i?9:1)*(j?9:1);
            if(x%q)return false;
            S[i][j]=x/q;
        }
    }
    LL d=1;
    for(int i=0;i<n;i++){
        D[i]=d;
        LL p=S[i][i];
        if(p<0)return false;
        if(!p){
            for(int j=i+1;j<n;j++)if(S[i][j])return false;
            continue;
        }
        for(int j=i+1;j<n;j++)for(int l=j;l<n;l++){
            Wide t=Wide(p)*S[j][l]-Wide(S[i][j])*S[i][l];
            assert(t%d==0);t/=d;
            if(t>bound||t< -bound){stopped=true;return true;}
            S[j][l]=(LL)t;
        }
        d=p;
    }
    return true;
}
// Enumerate a single atom. The least multiplicity can increase at each step.
void choose(int i,int mult,LL bottom,int x5,int y2){
    if(stopped)return;
    if(++visits>1500){stopped=true;return;}
    if(i==n){
        if(x5%5||y2%2)return;
        Atom b={mult,{}};
        copy(c,c+n,b.c.begin());atoms.push_back(b);
        if(atoms.size()>120)stopped=true;
        return;
    }
    int j=order[i],mx=sqrti(R[j][j]/mult);
    int l=i?3*eps[j]*c[0]:0;
    int lo=i? -mx+(mx+l+9000)%9:1;
    LL p=S[i][i],d=D[i];
    for(int x=lo;x<=mx;x+=i?9:1){
        if(!i&&x%9==0)continue;
        int g=i?lcm(mult,3*m[j]/gcd(3*m[j],x)):1;
        if(g>R[0][0])continue;
        int z=i?(x-l)/9:x;
        assert(-200<z&&z<200);
        LL u=d*z+offset[i][i];
        LL rem=d-g*(d-bottom);
        if(rem<0||Wide(g)*u*u>Wide(p)*rem)continue;
        LL next=bottom;
        if(p){
            Wide y=Wide(p)*bottom-Wide(u)*u;
            assert(y%d==0);
            next=(LL)(y/d);
            for(int r=i+1;r<n;r++){
                Wide v=Wide(p)*offset[i][r]-Wide(u)*S[i][r];
                assert(v%d==0);v/=d;
                if(v>(1LL<<52)||v< -(1LL<<52)){stopped=true;return;}
                offset[i+1][r]=(LL)v;
            }
        }else{
            for(int r=i+1;r<n;r++)offset[i+1][r]=offset[i][r];
        }
        c[j]=x;
        choose(i+1,g,next,i?(j<=3?x5+12*a[j]*x:x5):x,i?(j==3?y2+x:y2):x);
        if(stopped)return;
    }
}
// On a positive diagonal choose its first as yet unused contributor.
bool cover(vector<int>& allowed){
    if(++calls>150){stopped=true;return true;}
    if(!Z[0][0]){
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)if(Z[i][j])return false;
        return true;
    }
    vector<int> good;
    int count[N]={},g[N]={};
    for(int t:allowed)if(t>=0){
        const auto& b=atoms[t];
        bool ok=true;
        for(int j=0;j<n;j++)if(b.m*b.c[j]*b.c[j]>Z[j][j]){ok=false;break;}
        if(!ok)continue;
        good.push_back(t);
        for(int j=0;j<n;j++)if(b.c[j]){
            count[j]++;g[j]=gcd(g[j],b.m*b.c[j]*b.c[j]);
        }
    }
    int h=-1;
    for(int j=0;j<n;j++)if(Z[j][j]){
        if(!g[j]||Z[j][j]%g[j])return false;
        if(h<0||count[j]<count[h]||
          (count[j]==count[h]&&Z[j][j]/g[j]<Z[h][h]/g[h]))h=j;
    }
    for(int& t:good){
        const auto& b=atoms[t];
        if(!b.c[h])continue;
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)Z[i][j]-=b.m*b.c[i]*b.c[j];
        bool ok=true;
        for(int i=0;i<n&&ok;i++)for(int j=i+1;j<n;j++)
            if(LL(Z[i][j])*Z[i][j]>LL(Z[i][i])*Z[j][j]){ok=false;break;}
        if(ok&&cover(good))return true;
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)Z[i][j]+=b.m*b.c[i]*b.c[j];
        t=-1;
    }
    return false;
}

LL fails=0;
// Additional known columns on a partial graph can screen the F Gram.
bool partial(int end){
    tests++;
    A=graph::A; n=end+4;
    assert(n<=N);
    atoms.clear();stopped=false;visits=calls=0;
    m[0]=1;m[1]=m[2]=m[3]=0;
    for(int i=0;i<graph::n;i++){
        int j=graph::S[i].color()+1;
        m[j]=gcd(m[j],graph::S[i].m);
    }
    for(int i=1;i<4;i++)if(!m[i])m[i]=1;
    for(int i=4;i<n;i++)m[i]=graph::S[i-4].m;
    a[1]=1;a[2]=2;a[3]=0;
    for(int i=0;i<n;i++){
        eps[i]=i?sign3(A*(graph::img[i][0]/3)):0;
        for(int j=0;j<n;j++)Z[i][j]=R[i][j]=graph::mat[i][j];
        if(R[i][i]<0)return false;
    }
    iota(order,order+n,0);
    stable_sort(order+1,order+n,[](int x,int y){
        return R[x][x]*m[y]*m[y]<R[y][y]*m[x]*m[x];
    });
    if(!reduced())return false;
    if(!stopped)choose(0,1,1,0,0);
    if(stopped){limits++;return true;}
    raw+=atoms.size();
    vector<int> good(atoms.size());
    iota(good.begin(),good.end(),0);
    bool b=cover(good);if(stopped)limits++;return b;
}
bool ok(int end){
    if(end!=4&&end!=8&&end!=13)return true;
    if(partial(end))return true;
    fails++;return false;
}
}

// Check the span of the four indicators and all completed rows.
bool check(int q){
    checks++;
    int b=q+4;
    auto s=S[q];
    vec[b][q+1]=1;
    img[b][0]=3*s.m*s.k;
    for(int j=0;j<n;j++)img[b][j+1]=9*H[j][q];
    for(int i=0;i<=b;i++)mat[i][b]=mat[b][i]=dot(i,b);
    if(mat[b][b]<0)return false;
    for(int i=0;i<b;i++)if(mat[i][i]*mat[b][b]<mat[i][b]*mat[i][b])return false;
    return psd<I>(b+1)&&(n<12||gram::ok(q+1));
}
using word=unsigned long long;
struct rep {vector<word> colors;vector<signed char> mat;};
std::unordered_map<word,vector<rep>> caches[N+1];
ll allraw=0;
// Suppression only after an exact simultaneous permutation test.
bool unique_graph(int level){
    auto& reps=caches[level];
    if(level==n)allraw++;
    if(reps.size()>10000)reps.clear();
    vector<word> z(n),q(n);
    for(int i=0;i<n;i++)z[i]=(i&&(!(S[i]==S[i-1])||i==level))? i+1:(i?z[i-1]:1);
    for(int k=0;k<5;k++){
        for(int i=0;i<n;i++){
            word t=z[i]*0xd45716f817ae3bb7ULL;
            for(int j=0;j<n;j++)if(H[i][j]){
                word h=(z[j]*13+H[i][j]+3)*0xb064b5eca265a2b5ULL;
                t+=h^(h>>29);
            }
            q[i]=t;
        }
        z.swap(q);
    }
    word key=0;for(auto t:z)key^=(t^(t>>11))*t;
    auto&H0 = reps[key];
    int order[N],answ[N];bool used[N]={};
    int ncolors[N]={};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)ncolors[i]+=(z[i]==z[j]);
    for(int i=0;i<n;i++){
        int best=-1,costbest=-99999;
        for(int j=0;j<n;j++)if(!used[j]){
            int cost=-ncolors[j];
            for(int k=0;k<i;k++)if(H[j][order[k]])cost+=100;
            if(cost>costbest){best=j;costbest=cost;}
        }
        order[i]=best;used[best]=true;
    }
    fill_n(used,n,false);
    for(auto&f:H0){
        int budget=4000;
        auto rec=[&](auto&& self,int p)->bool{
            if(p==n)return true;
            if(--budget<0)return false;
            int i=order[p];
            for(int j=0;j<n;j++){
                if((i<level)!=(j<level)||used[j]||f.colors[j]!=z[i]||!(S[j]==S[i]))continue;
                if(H[i][i]!=f.mat[j*n+j])continue;
                int k=0;
                while(k<p&&H[i][order[k]]==f.mat[j*n+answ[k]]&&H[order[k]][i]==f.mat[answ[k]*n+j])k++;
                if(k<p)continue;
                answ[p]=j;used[j]=true;
                if(self(self,p+1))return true;
                used[j]=false;
            }
            return false;
        };
        if(rec(rec,0))return false;
    }
    if(H0.size()<500){
        rep f;f.colors=z;
        f.mat.reserve(n*n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)f.mat.push_back(H[i][j]);
        H0.push_back(move(f));
    }
    return true;
}


bool screen(int);
void emit(){
    if(!screen(n))return;
    if(!unique_graph(n))return;
    ans++;
    printf("%d %d",A,n);
    for(int i=0;i<n;i++)printf(" %d %d %d",S[i].a,S[i].k,S[i].m);
    for(int i=0;i<n;i++)for(int j=i;j<n;j++)printf(" %d",H[i][j]);
    putchar('\n');
}
void solve(int q);
bool same(int i,int j,int q){
    return S[i]==S[j]&&equal(H[i],H[i]+q,H[j]);
}
int left(int t){return abs(need[t][0])+abs(need[t][1])+abs(need[t][2]);}
int degreeX(const row& a){
    if(!a.a)return 0;
    int d=abs(a.a)==1?((a.a-A*a.k)%3==0?192:48):(a.a-A*a.k)%3==0?24:96;
    return (d/3-A*a.k)%3==0?d:-d;
}
int choicesD(int i,int*z){
    auto s=S[i];
    if(s.a){z[0]=degreeX(s);return 1;}
    int count=0;
    for(int d:{15,75,375}){
        if(d==15&&s.m%4)continue;
        z[count++]=((d/3-A*s.k)%3==0?d:-d);
    }
    return count;
}
// If two rows saturate a two by two minor of either endpoint bound,
// their null vector is already a global endpoint eigenvector.
bool pairs(int i,int d,int j,int e){
    if(!H[i][j])return true;
    int x=H[i][j],w=x*H[j][i];
    auto a=S[i],b=S[j];
    for(int t:{-2,2}){
        if((t-d)*(t-e)!=w)continue;
        int p=x*a.m,q=(t-d)*b.m;
        if(p*a.k+q*b.k)return false;
        int u[3]={a.i,a.j,a.v},v[3]={b.i,b.j,b.v};
        u[a.color()]-=t*a.sg();v[b.color()]-=t*b.sg();
        for(int k=0;k<3;k++)if(p*u[k]+q*v[k])return false;
        for(int k=0;k<i;k++)if(p*H[i][k]+q*H[j][k])return false;
        int U[3],V[3];int m=choicesD(i,U),l=choicesD(j,V);
        bool ok=false;
        for(int k=0;k<m;k++)for(int h=0;h<l;h++)
            if((p*U[k]+q*V[h])%(t==-2?27:9)==0)ok=true;
        if(!ok)return false;
    }
    return true;
}
bool diag(int i,int q,int d){
    int c=S[i].color(),x=need[i][c];
    if(left(i)-abs(x)+abs(x-d*S[i].sg())+abs(d)>r[i])return false;
    for(int j=0;j<q;j++)if(!pairs(j,H[j][j],i,d))return false;
    return true;
}
// On an endpoint scale nonvacuum coordinates by 1/3. The resulting
// integral symmetric forms have diagonals at most 35 and 3m_i.
// If positive semidefinite, every minor is at most 35*3^35 < 2^61.
// The guard only skips a test, never discards a case by overflow.
using wide=__int128;
ll gabs(ll x){return x<0?-x:x;}
bool endpoint(int t,int mask,int end){
    ll M[N][N]={};
    int rows[N],q=1;
    bool other_single=false;
    for(int i=0;i<end;i++){
        if(mask&(S[i].a?1:2))rows[q++]=i;
        else if(S[i].m==1)other_single=true;
    }
    M[0][0]=(t==2?27-A:A+9);
    int sg=t/2;
    for(int i=1;i<q;i++){
        int r=rows[i],m=S[r].m;
        M[0][i]=M[i][0]=-sg*m*S[r].k;
        for(int j=1;j<q;j++)M[i][j]=m*(2*(i==j)-sg*H[r][rows[j]]);
    }
    ll D=1;bool free_[N]={};
    for(int a=0;a<q;a++){
        ll p=M[a][a];
        if(p<0)return false;
        if(!p){
            for(int b=a+1;b<q;b++)if(M[a][b])return false;
            free_[a]=true;continue;
        }
        for(int i=0;i<q;i++)if(i!=a){
            for(int j=a+1;j<q;j++){
                wide x=((wide)p*M[i][j]-(wide)M[i][a]*M[a][j])/D;
                if(x>(wide(1)<<61)||x<-(wide(1)<<61))return true;
                M[i][j]=(ll)x;
            }
        }
        D=p;
    }
    // The unreduced pivot columns are not consulted. Free columns must
    // be carried through later eliminations as well. A free column has
    // no lower entries, hence only the ratio to the pivot matters.
    for(int f=0;f<q;f++)if(free_[f]){
        ll z[N]={},g=0;
        z[f]=M[f][f]; // denominator replaced below
        // Store the last pivot preceding this free column.
        ll last=1;
        for(int i=0;i<f;i++)if(!free_[i]){
            last=M[i][i];z[i]=-M[i][f];
        }
        z[f]=last;
        z[0]*=3;
        for(int i=0;i<=f;i++)g=gcd(g,gabs(z[i]));
        if(t==-2&&other_single&&((z[0]/g)%9))return false;
        int md=t==-2?27:9;
        unsigned int bits=1u<<(((z[0]/g)%md+md)%md);
        for(int i=1;i<=f;i++)if(z[i]){
            int r=rows[i],v[3],L=choicesD(r,v);
            unsigned int nxt=0;
            int factor=(int)((z[i]/g)%md)*S[r].m;
            for(int l=0;l<L;l++){
                // Both v and the endpoint kernel coordinates are in the
                // reflected basis. Their pairing has the same sign as in P.
                int rot=(factor*v[l]%md+md)%md;
                nxt|=(bits<<rot)|(bits>>(md-rot));
            }
            bits=nxt&((1u<<md)-1);
        }
        if(!(bits&1))return false;
    }
    return true;
}
bool screen(int end){
    return endpoint(2,3,end)&&endpoint(-2,3,end)
        &&endpoint(-2,1,end)&&endpoint(-2,2,end);
}


bool future(int q){
    for(int i=q+1;i<n;i++)if(H[i][q]){
        if(!(diag(i,q+1,0)||diag(i,q+1,1)||diag(i,q+1,-1)))return false;
    }
    return true;
}


void edges(int q,int t){
    nodes++;
    if(left(q)>r[q])return;
    if(!left(q)){
        bool ok=true;
        for(int i=q+1;i+1<n;i++)if(same(i,i+1,q)&&H[i][q]>H[i+1][q])ok=false;
        if(ok&&future(q)&&check(q)){
            if(n<14||q+2>=n||q%4!=3||endpoint(2,3,q+1))
            if(n<12||q<3||q+1==n||(!(q%2)&&n-q>4)||unique_graph(q+1))solve(q+1);
        }
        if(r[q]<2)return;
    }
    for(int i=t;i<n;i++){
        if(!r[i])continue;
        int small=min(S[i].m,S[q].m),large=max(S[i].m,S[q].m);
        if(large%small)continue;
        int w=large/small;
        if(w>min(r[i],r[q]))continue;
        int x=S[i].color(),y=S[q].color();
        for(int s:{-1,1}){
            int v=s*(S[i].m/small),u=s*(S[q].m/small);
            if(i>q+1&&same(i-1,i,q)&&H[i-1][q]>u)continue;
            need[i][y]-=S[q].sg()*u;
            need[q][x]-=S[i].sg()*v;
            if(left(i)<=r[i]-w&&left(q)<=r[q]-w){
                r[i]-=w;r[q]-=w;
                H[q][i]=v;H[i][q]=u;
                edges(q,i+1);
                H[q][i]=H[i][q]=0;
                r[i]+=w;r[q]+=w;
            }
            need[i][y]+=S[q].sg()*u;
            need[q][x]+=S[i].sg()*v;
        }
    }
}
void solve(int q){
    if(q==n){emit();return;}
    for(int d=-1;d<=1;d++){
        if(!diag(q,q,d))continue;
        H[q][q]=d;r[q]-=abs(d);
        need[q][S[q].color()]-=S[q].sg()*d;
        edges(q,q+1);
        need[q][S[q].color()]+=S[q].sg()*d;
        H[q][q]=0;r[q]+=abs(d);
    }
}
void process(){
    lists++;for(int i=0;i<=n;i++)caches[i].clear();
    weight[0]=1;
    for(int i=0;i<n+4;i++)for(int j=0;j<=n;j++)vec[i][j]=img[i][j]=0;
    vec[0][0]=1;img[0][0]=A-9;
    for(int i=0;i<n;i++){
        auto s=S[i];int c=s.color()+1;
        r[i]=s.cap();need[i][0]=s.i;need[i][1]=s.j;need[i][2]=s.v;
        weight[i+1]=s.m;
        vec[c][i+1]=s.sg();
        img[0][i+1]=3*s.k;img[c][0]+=3*s.k*s.m*s.sg();
        img[1][i+1]=9*s.i;img[2][i+1]=9*s.j;img[3][i+1]=9*s.v;
    }
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)mat[i][j]=dot(i,j);
    solve(0);
}

long long pass=0,pr=0,pref=0;
inline int needat(const row& a,int j){return (j==0?a.i:j==1?a.j:a.v)*a.sg();}
// Every cancellation uses two units of extra row weight.
bool easy(){
 int lp[3][3]={},u[3]={};
 for(int i=0;i<n;i++){
    auto t=S[i];int c=t.color();
    if(t.lack()<0)return false;
    for(int k=0;k<3;k++)lp[c][k]+=t.m*abs(needat(t,k));
    u[c]+=2*t.m*(t.lack()/2);
 }
 for(int c=0;c<3;c++){
    int x=0;
    for(int k=0;k<3;k++)x+=max(0,lp[k][c]-lp[c][k]);
    if(x>u[c])return false;
 }
 return true;
}
// Require enough locally available neighbors of each sign.
bool compat(){
 int link[3][3][36]={},sum[3][3][36]={},cst[3][3][36]={};
 for(int i=0;i<n;i++){
    auto t=S[i];int a=t.color(),m=t.m;
    int avail[3]={},g[3]={};
    for(int j=0;j<n;j++){
        auto q=S[j];int b=q.color(),v=q.m;
        int x=needat(t,b),y=needat(q,a);
        if(!x)continue;
        int h=min(m,v),d=max(m,v);
        if(d%h)continue;
        int w=d/h;
        if(w>min(t.cap(),q.cap()))continue;
        int s=x<0?-1:1;
        if(t.lack()+abs(x)-abs(x-s*v/h)<w||q.lack()+abs(y)-abs(y-s*m/h)<w)continue;
        avail[b]+=v/h;g[b]=gcd(g[b],v/h);
    }
    for(int b=0;b<3;b++){
        int val=abs(needat(t,b));
        if(val>avail[b])return false;
        if(val&&val%g[b]&&t.lack()<2)return false;
    }
 }
 return true;
}
row prof[N];
int Np;
// Partition each multiplicity into orbits in increasing order.
void orb(int q,int rem,int first){
 if(q==Np){
    lists++;
    if(!easy()||!compat())return;
    lists--;pass++;
    row old[N];copy(S,S+n,old);
    sort(S,S+n,[](auto& a,auto& b){
        return make_tuple(a.lack(),-a.k,-a.m,a.a,a.i,a.j,a.v)<make_tuple(b.lack(),-b.k,-b.m,b.a,b.i,b.j,b.v);
    });
    process();
    copy(old,old+n,S);
    return;
 }
 if(!rem){orb(q+1,q+1==Np?0:prof[q+1].m,1);return;}
 auto t=prof[q];
 int min_=(abs(t.a)==2&&(t.a-A*t.k)%3==0?2:1);
 for(int m=first;m<=rem;m++){
    if(m%min_||43200%m)continue;
    t.m=m;if(t.lack()<0)continue;
    S[n++]=t;
    orb(q,rem-m,m);
    n--;
 }
}
int enumerate_graphs(){
 int a,b;
 while(scanf("%d%d%d",&A,&a,&b)==3){
    Np=a+b;
    for(int i=0;i<Np;i++){
        auto&s=prof[i];
        if(scanf("%d%d%d%d%d%d",&s.a,&s.k,&s.i,&s.j,&s.v,&s.m)!=6)return 2;
        S[i]=s;
        S[i].m=abs(s.a)==2&&(s.a-A*s.k)%3==0?2:1;
    }
    pr++;
    int lp[3][3]={},u[3]={};
    for(int i=0;i<Np;i++){
        auto t=S[i];int c=t.color(),k=prof[i].m;
        if(t.lack()<0)return 3;
        for(int j=0;j<3;j++)lp[c][j]+=k*abs(needat(t,j));
        u[c]+=2*k*(t.lack()/2);
    }
    bool ok=true;
    for(int c=0;c<3;c++){
        int x=0;
        for(int k=0;k<3;k++)x+=max(0,lp[k][c]-lp[c][k]);
        if(x>u[c])ok=false;
    }
    if(ok){pref++;n=0;orb(0,prof[0].m,1);}
    if(pr%50000==0)fprintf(stderr,"pr %lld pref %lld lists %lld pass %lld nodes %lld checks %lld graphs %lld raw %lld\n",pr,pref,lists,pass,nodes,checks,ans,allraw);
 }
 fprintf(stderr,"pr %lld pref %lld lists %lld pass %lld nodes %lld checks %lld graphs %lld raw %lld\n",pr,pref,lists,pass,nodes,checks,ans,allraw);
 fprintf(stderr,"partial Gram tests %lld, no decomposition %lld, limits %lld\n",gram::tests,gram::fails,gram::limits);
 return ferror(stdin)||ferror(stdout)?1:0;
}
}

namespace complete {
// Exact necessary Gram tests for the two complementary sectors.
// An inconclusive test keeps the graph. Run without -DNDEBUG.
using namespace std;
using LL=long long;
using Wide=__int128_t;
constexpr int N=37;
constexpr LL bound=1LL<<45;
struct Atom{
    int m;
    array<int,N> c;
};
int n,A; bool negativeA;
int a[N],k[N],m[N],eps[N],B[N][N],R[N][N],order[N],Z[N][N];
LL S[N][N],D[N],offset[N][N];
vector<Atom> atoms;
int c[N];
bool stopped=false;
LL visits,calls,limits=0;
LL tests=0,raw=0,retained=0;
int sqrti(int x){
    int k=0;while((k+1)*(k+1)<=x)k++;return k;
}
int sign3(int x){x=(x+30000)%3;return x==2?-1:x;}
// Gram in coordinates l, (c_i-3 eps_i l)/9. Fraction-free elimination.
bool reduced(){
    for(int i=0;i<n;i++){
        int b=order[i];
        for(int j=i;j<n;j++){
            int t=order[j];
            LL x=R[b][t]-3*eps[b]*R[0][t]-3*eps[t]*R[b][0]+9*eps[b]*eps[t]*R[0][0];
            int q=(i?9:1)*(j?9:1);
            if(x%q)return false;
            S[i][j]=x/q;
        }
    }
    LL d=1;
    for(int i=0;i<n;i++){
        D[i]=d;
        LL p=S[i][i];
        if(p<0)return false;
        if(!p){
            for(int j=i+1;j<n;j++)if(S[i][j])return false;
            continue;
        }
        for(int j=i+1;j<n;j++)for(int l=j;l<n;l++){
            Wide t=Wide(p)*S[j][l]-Wide(S[i][j])*S[i][l];
            assert(t%d==0);t/=d;
            if(t>bound||t< -bound){stopped=true;return true;}
            S[j][l]=(LL)t;
        }
        d=p;
    }
    return true;
}
// Enumerate a single atom. The least multiplicity can increase at each step.
void choose(int i,int mult,LL bottom,int x5,int y2){
    if(stopped)return;
    if(++visits>300000){stopped=true;return;}
    if(i==n){
        if((x5%5 || y2%2)&&(!negativeA || c[0]%3 || (x5%5 && y2%2)))return;
        Atom b={mult,{}};
        copy(c,c+n,b.c.begin());atoms.push_back(b);
        if(atoms.size()>400)stopped=true;
        return;
    }
    int j=order[i],mx=sqrti(R[j][j]/mult);
    int l=i?3*eps[j]*c[0]:0;
    int lo=i? -mx+(mx+l+9000)%9:1;
    LL p=S[i][i],d=D[i];
    for(int x=lo;x<=mx;x+=i?9:1){
        if(!i&&x%9==0)continue;
        int g=i?lcm(mult,3*m[j]/gcd(3*m[j],x)):1;
        if(g>R[0][0])continue;
        int z=i?(x-l)/9:x;
        assert(-200<z&&z<200);
        LL u=d*z+offset[i][i];
        LL rem=d-g*(d-bottom);
        if(rem<0||Wide(g)*u*u>Wide(p)*rem)continue;
        LL next=bottom;
        if(p){
            Wide y=Wide(p)*bottom-Wide(u)*u;
            assert(y%d==0);
            next=(LL)(y/d);
            for(int r=i+1;r<n;r++){
                Wide v=Wide(p)*offset[i][r]-Wide(u)*S[i][r];
                assert(v%d==0);v/=d;
                if(v>(1LL<<52)||v< -(1LL<<52)){stopped=true;return;}
                offset[i+1][r]=(LL)v;
            }
        }else{
            for(int r=i+1;r<n;r++)offset[i+1][r]=offset[i][r];
        }
        c[j]=x;
        choose(i+1,g,next,i?x5+12*a[j]*x:x,i?y2+(a[j]?0:x):x);
        if(stopped)return;
    }
}
// On a positive diagonal choose its first as yet unused contributor.
bool cover(vector<int>& allowed){
    if(++calls>5000){stopped=true;return true;}
    if(!Z[0][0]){
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)if(Z[i][j])return false;
        return true;
    }
    vector<int> good;
    int count[N]={},g[N]={};
    for(int t:allowed)if(t>=0){
        const auto& b=atoms[t];
        bool ok=true;
        for(int j=0;j<n;j++)if(b.m*b.c[j]*b.c[j]>Z[j][j]){ok=false;break;}
        if(!ok)continue;
        good.push_back(t);
        for(int j=0;j<n;j++)if(b.c[j]){
            count[j]++;g[j]=gcd(g[j],b.m*b.c[j]*b.c[j]);
        }
    }
    int h=-1;
    for(int j=0;j<n;j++)if(Z[j][j]){
        if(!g[j]||Z[j][j]%g[j])return false;
        if(h<0||count[j]<count[h]||
          (count[j]==count[h]&&Z[j][j]/g[j]<Z[h][h]/g[h]))h=j;
    }
    for(int& t:good){
        const auto& b=atoms[t];
        if(!b.c[h])continue;
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)Z[i][j]-=b.m*b.c[i]*b.c[j];
        bool ok=true;
        for(int i=0;i<n&&ok;i++)for(int j=i+1;j<n;j++)
            if(LL(Z[i][j])*Z[i][j]>LL(Z[i][i])*Z[j][j]){ok=false;break;}
        if(ok&&cover(good))return true;
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)Z[i][j]+=b.m*b.c[i]*b.c[j];
        t=-1;
    }
    return false;
}
bool screen(bool active){
    tests++;atoms.clear();stopped=false;visits=calls=0;
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){
        int x=(active?162:324)*m[i]*(i==j);
        if(active)x+=9*m[i]*B[i][j];
        else for(int h=0;h<n;h++)x-=m[i]*B[i][h]*B[h][j];
        R[i][j]=R[j][i]=Z[i][j]=x;
        if(i==j&&x<0)return false;
    }
    assert(R[0][0]<=324);
    iota(order,order+n,0);
    stable_sort(order+1,order+n,[](int x,int y){
        return R[x][x]*m[y]*m[y]<R[y][y]*m[x]*m[x];
    });
    if(!reduced())return false;
    if(!stopped)choose(0,1,1,0,0);
    if(stopped){limits++;return true;}
    raw+=atoms.size();
    vector<int> good(atoms.size());
    iota(good.begin(),good.end(),0);
    bool b=cover(good);if(stopped)limits++;return b;
}
void stats(){
    cerr<<"tested "<<tests<<" retained "<<retained<<" limits "<<limits<<" atoms "<<raw<<'\n';
}
int prune(bool active){
    ios::sync_with_stdio(false);
    string line;
    while(getline(cin,line)){
        istringstream inp(line);
        inp>>A>>n;n++;
        assert(inp&&n>1&&n<=36&&-8<=A&&A<=26);
        m[0]=1;a[0]=k[0]=eps[0]=0;B[0][0]=A-9;
        for(int i=1;i<n;i++){
            inp>>a[i]>>k[i]>>m[i];
            assert(inp&&abs(a[i])<=2&&0<k[i]&&k[i]<=5&&0<m[i]&&m[i]<=35);
            eps[i]=sign3(m[i]*A*k[i]);
            B[0][i]=3*k[i]*m[i];B[i][0]=3*k[i];
        }
        for(int i=1;i<n;i++)for(int j=i;j<n;j++){
            int x;inp>>x;
            assert(inp&&abs(x)<=3&&x*m[i]%m[j]==0);
            B[i][j]=9*x;B[j][i]=9*(x*m[i]/m[j]);
            assert(abs(B[j][i])<=27);
        }
        negativeA=active;if(screen(active)){cout<<line<<'\n';retained++;}
        if(tests%10000==0)stats();
    }
    stats();return cin.bad()||!cout?1:0;
}
}

namespace degrees {
using namespace std;
using LL=long long;
int r,m;
struct Col {
    int width;
    vector<LL> wt;
    vector<LL> vals;
};
struct Constraint {
    LL P,v;
    vector<LL> row;
};
vector<LL> mod,target;
vector<Col> C;
vector<vector<Constraint>> cons;
LL steps;
constexpr LL cut=10000000;
LL pos(LL v,LL n){v%=n;return v<0?v+n:v;}
LL inverse(LL a,LL n){
    LL b=n,u=1,v=0;
    while(b){
        LL q=a/b;
        a-=q*b;swap(a,b);
        u-=q*v;swap(u,v);
    }
    assert(a==1);return pos(u,n);
}
// Eliminate from the last variable. A pivot of valuation v_p(v) leaves
// the condition obtained by multiplying that pivot row by P/v.
bool triangular(LL p){
    vector<LL> mult(r);
    LL P=1;
    for(int i=0;i<r;i++){
        LL v=1;while(mod[i]%(v*p)==0)v*=p;
        mult[i]=v;P=max(P,v);
    }
    if(P==1)return true;
    vector<vector<LL>> A(r,vector<LL>(m+1));
    for(int i=0;i<r;i++){
        for(int j=0;j<m;j++)A[i][j]=pos(C[j].wt[i]*(P/mult[i]),P);
        A[i][m]=pos(target[i]*(P/mult[i]),P);
    }
    for(int j=m;j-->0;){
        LL v=P;int k=-1;
        for(int i=0;i<r;i++){
            LL t=gcd(P,A[i][j]);
            if(t<v){k=i;v=t;}
        }
        if(k<0)continue;
        auto& R=A[k];
        LL u=inverse(R[j]/v,P);
        for(auto& a:R)a=pos(a*u,P);
        assert(R[j]==v);
        cons[j].push_back({P,v,R});
        for(int i=0;i<r;i++)if(i!=k&&A[i][j]){
            LL q=A[i][j]/v;
            for(int b=0;b<=m;b++)A[i][b]=pos(A[i][b]-q*R[b],P);
        }
        for(auto& a:R)a=pos(a*(P/v),P);
    }
    for(auto& R:A)if(R[m])return false;
    return true;
}
vector<LL> assigned;
// Restore variables from the first. Check each stored congruence exactly.
bool rec(int j){
    if(j==m)return true;
    LL b[3];
    auto& tests=cons[j];
    for(int w=0;w<(int)tests.size();w++){
        auto& t=tests[w];
        LL v=t.row[m];
        for(int i=0;i<j;i++)v-=assigned[i]*t.row[i];
        b[w]=pos(v,t.P);
        if(b[w]%t.v)return false;
    }
    for(auto a:C[j].vals){
        if(++steps>cut)return true;
        bool ok=true;
        for(int w=0;w<(int)tests.size();w++){
            auto& t=tests[w];
            if(pos(t.v*a,t.P)!=b[w]){ok=false;break;}
        }
        if(ok){assigned[j]=a;if(rec(j+1))return true;}
    }
    return false;
}
bool solve(){
    steps=0;
    for(auto& c:C){
        LL k=c.vals.front(),g=0;
        for(auto a:c.vals)g=gcd(g,a-k);
        if(!g)g=1;
        for(auto& a:c.vals)a=(a-k)/g;
        for(int i=0;i<r;i++){
            target[i]=pos(target[i]-k*c.wt[i],mod[i]);
            c.wt[i]=pos(c.wt[i]*g,mod[i]);
        }
    }
    stable_sort(C.begin(),C.end(),[](const auto& a,const auto& b){return a.width<b.width;});
    cons.clear();cons.resize(m);assigned.resize(m);
    for(LL p:{2,3,5})if(!triangular(p))return false;
    return rec(0);
}
int fit(){
    int id,cnt=0,open=0,big=0;
    LL total=0;
    while(scanf("%d%d%d",&id,&r,&m)==3){
        assert(0<r&&r<=100&&0<=m&&m<=1000);
        mod.resize(r);target.resize(r);
        for(auto& x:mod){int q=scanf("%lld",&x);assert(q==1&&0<x&&x<(1LL<<30));}
        for(auto& x:target){int q=scanf("%lld",&x);assert(q==1&&0<=x&&x<(1LL<<30));}
        C.clear();C.resize(m);
        for(auto& c:C){
            int n;int t=scanf("%d",&n);assert(t==1&&n>0);c.width=n;
            c.wt.resize(r);c.vals.resize(n);
            for(auto& x:c.wt){int q=scanf("%lld",&x);assert(q==1&&0<=x&&x<(1LL<<30));}
            for(auto& x:c.vals){int q=scanf("%lld",&x);assert(q==1&&x>-(1LL<<20)&&x<(1LL<<20));}
        }
        cnt++;
        if(solve()){
            if(steps>cut){printf("%d big\n",id);big++;}
            else{printf("%d possible\n",id);open++;}
        }
        total+=steps;
        if(cnt%5000==0)fprintf(stderr,"%d: %d large %d possible, %lld steps\n",cnt,big,open,total);
    }
    fprintf(stderr,"%d: %d large %d possible, %lld steps\n",cnt,big,open,total);
    return ferror(stdin)||ferror(stdout)?1:0;
}
}

int main(int argc, char **argv) {
    
    if (argc != 2 && argc != 3) return 2;
    if (argc == 3) rows::part_index = std::stoul(argv[2]);
    if ((std::string(argv[1])=="profiles" || std::string(argv[1])=="empty")
            && rows::part_index >= rows::PARTS) return 2;

    const std::string mode = argv[1];
    if (mode == "empty") return rows::enumerate_profiles(true);
    if (mode == "profiles") return rows::enumerate_profiles(false);
    if (mode == "graphs") return graph::enumerate_graphs();
    if (mode == "F") return complete::prune(false);
    if (mode == "A") return complete::prune(true);
    if (mode == "fit") return degrees::fit();
    return 2;
}
