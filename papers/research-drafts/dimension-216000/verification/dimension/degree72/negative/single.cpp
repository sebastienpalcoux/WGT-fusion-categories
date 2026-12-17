
#include <bits/stdc++.h>
using namespace std;
constexpr int N=16;
using vi=vector<int>;
int n,m,h,k,r[N],w[N],Q[N][N],B[N][N],U[N][N];
int dot(int row[N],int j=0,int b=0){
    int y=0;for(int i=j;i<(b?b:n);i++)y+=row[i]*r[i];return y;
}
vi AH,AL;
int color(int x){x=abs(x);return x==14||x==98?1:x==10||x==50?2:0;}
struct Opt {int x,y,c;};
struct Edge{
    int i,j,xi,xj;
    unordered_map<int,vector<Opt>> M;
    vector<Opt>* opt;
    void init(int a,int b){
        i=a;j=b;M.clear();
        xi=Q[i][i]?35:1120;xj=j<0?1:Q[j][j]?35:1120;
        for(int x:AH)for(int y:AH){
            int c=color(x)|(j==-1?0:color(y));
            if(j<0)y=0;
            // 836 = 4 modulo 32 and -4 modulo 35.
            int fi=(836-B[i][i])*x-(j<0?0:B[i][j]*y);
            int fj=j<0?0:(836-B[j][j])*y-B[j][i]*x;
            int u=((fi%xi+xi)%xi)*xj+(fj%xj+xj)%xj;
            M[u].push_back({x,y,c});
            if(j<0)break;
        }
    }
    bool start(){
        int u=dot(B[i],0,m)%xi;
        int v=j<0?0:dot(B[j],0,m)%xj;
        auto it=M.find(((u+xi)%xi)*xj+(v+xj)%xj);
        if(it==M.end())return false;
        opt=&it->second;return true;
    }
} e[N];int ne;
int dots[N];
struct Choices{vector<Opt> opts;int i,j,c;}; Choices C[N];
long long cnt[7];
int mod(int a,int L){a%=L;return a<0?a+L:a;}
bool odd(int p){
    // z = (B-4I)r/32 + Q t/32, t integral at p.
    // -4z = r mod 35 already satisfied by t=0. Enforce at all positions
    // where p | r stronger 0 modulo (r)_p, p=3 without -4z=r requirement.
    int L=p==3?3:p*p, t[N][N+1],b=0;
    for(int i=0;i<n;i++){
        int d=gcd(r[i],L);if(p!=3)d=max(p,d);
        if(d==1)continue;
        if(!Q[i][i]){
            if(r[i]%p==0 && dots[i]%d)return false;
            continue;
        }
        // requested rhs for 32z ≡ -8r if d=p,p!=3; ≡0 otherwise.
        int y=mod((p!=3&&d==p?-8*r[i]:0)-dots[i],d);
        for(int j=0;j<n;j++)t[b][j]=mod(Q[i][j],d)*(L/d);
        t[b++][n]=y*(L/d);
    }
    int a=0;
    for(int f=1;f<L;f*=p)for(int j=0;j<n;j++){
        int u=a;while(u<b&&t[u][j]/f%p==0)u++;
        if(u==b)continue;
        for(int l=0;l<=n;l++)swap(t[u][l],t[a][l]);
        int x=t[a][j]/f,Y=1;while((x*Y)% (L/f)!=1)Y++;
        for(int i=a+1;i<b;i++){
            int c=(t[i][j]/f*Y)%L;if(!c)continue;
            for(int l=0;l<=n;l++)t[i][l]=mod(t[i][l]-t[a][l]*c,L);
        }
        if(t[a][n]%f)return false;
        a++;
    }
    for(int i=a;i<b;i++)if(t[i][n])return false;
    return true;
}
bool coupled(int,int);
void endit(){
    int u=0,v=0,t=0;
    for(int i=0;i<n;i++){
      if(r[i]%5)u|=1<<i;
      if(r[i]%7)v|=1<<i;
      if(r[i]%3)t|=1<<i;
    }
    if(!coupled(u,t)&&!coupled(v,t))return;
 cnt[2]++;
 for(int i=0;i<n;i++){
    int v=dot(B[i])-4*r[i];dots[i]=v;
    if(i<m){
       if((v+8*r[i])%35)return;
       if(!Q[i][i]&&v%(32*r[i]))return;
    }
    if(Q[i][i]&&dot(Q[i]))return;
    if(dot(U[i])%32)return;
 }
 cnt[3]++;
 if(!odd(3)||!odd(5)||!odd(7))return;
 cnt[4]++;
 cout<<k;for(int i=0;i<n;i++)cout<<' '<<r[i];cout<<'\n';
}
using L=long long;
using I=__int128;
int rank0[1<<16],hu[1<<16],all,low;
bool stage[1<<6][1<<6],both;
// Rank tests use the positive semidefinite weighted matrix B+4I.
void ranks(){
 L A[N][N];
 for(int mask=1;mask<(1<<n);mask++){
    int id[N],s=0;
    for(int i=0;i<n;i++)if(mask>>i&1)id[s++]=i;
    for(int i=0;i<s;i++)for(int j=0;j<s;j++)
       A[i][j]=B[id[i]][id[j]]+4*(i==j);
    int r=0;L D=1;
    for(int j=0;j<s;j++){
       L d=A[j][j];if(!d)continue;
       assert(d>0);
       for(int i=j+1;i<s;i++)for(int l=j+1;l<s;l++){
           I v=I(A[i][l])*d-I(A[i][j])*A[j][l];
           assert(v%D==0);A[i][l]=v/D;
       }
       D=d;r++;
    }
    rank0[mask]=r;
 }
}

int sgn[N][N];
void prepare(){
   ranks();all=(1<<n)-1;low=(1<<m)-1;assert(m<=6);
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
      bool eq=true,op=true;
      for(int a=0;a<n;a++)eq&=(B[i][a]==B[j][a]),op&=(B[i][a]==-B[j][a]);
      sgn[i][j]=eq?1:op?-1:0;
   }
   for(int u=0;u<=all;u++){
      hu[u]=0;
      for(int i=m;i<n;i++)if((u>>i&1)&&rank0[u]==rank0[u^(1<<i)])hu[u]|=1<<i;
   }
   memset(stage,0,sizeof(stage));both=false;
   for(int u=0;u<=low;u++)for(int v=0;v<=low;v++)
    if(hu[(all^low)|u]||hu[(all^low)|v])both=stage[u][v]=true;
}
bool coupled(int mask,int contact){
  return rank0[mask]<rank0[mask&contact]+rank0[mask&~contact];
}
// For at least one prime a high three-free column must be dependent
// on other columns of its own color. Temporarily include every remaining
// unassigned position in both sets when testing this necessary condition.
void stagego(int t,int u,int v,int a,int open){
   int bu=u|open,bv=v|open;
   if(!(hu[bu]&(a|open))&&!(hu[bv]&(a|open)))return;
   if(!open){
      if(!coupled(u,a)&&!coupled(v,a))return;
      
      endit();return;
   }
   auto &E=C[t];int i=E.i,j=E.j;
   int left=open^(1<<i);if(j>=0)left^=1<<j;
   if(j<0)for(int b=m;b<n;b++)if((open>>b&1)==0&&sgn[i][b]){
      int x=sgn[i][b]*r[b];for(auto &op:E.opts)if(op.x==x){
          r[i]=x;stagego(t+1,u+((x%5!=0)<<i),v+((x%7!=0)<<i),a+((x%3!=0)<<i),left);break;
      }return;
   }
   auto fill=[&](int pos,int x,int &u,int &v,int &a){
       if(x%5!=0)u|=1<<pos;if(x%7!=0)v|=1<<pos;if(x%3!=0)a|=1<<pos;
       for(int b=m;b<n;b++)if((open>>b&1)==0&&sgn[pos][b]&&x!=sgn[pos][b]*r[b])return false;
       r[pos]=x;return true;
   };
   for(auto [x,y,c0]:E.opts){
      int u0=u,v0=v,a0=a;
      if(!fill(i,x,u0,v0,a0))continue;
      if(j>=0&&!fill(j,y,u0,v0,a0))continue;
      stagego(t+1,u0,v0,a0,left);
   }
}

// Match additive signatures of partial rows. A collision only requires
// repeating the exact tests in endit(). All hash arithmetic wraps unsigned.
struct Sig {
 uint64_t exact;
 int a0,a1,b0,b1;
 void add(const Sig &s,int value){
    exact+=s.exact*uint64_t(value);
    a0+=s.a0*value;a1+=s.a1*value;b0+=s.b0*value;b1+=s.b1*value;
 }
 uint64_t hash(int sign){
    uint64_t v=exact*sign;
    v=35*v+mod(sign*a0,35);v=35*v+mod(sign*a1,35);
    v=32*v+mod(sign*b0,32);v=32*v+mod(sign*b1,32);
    return v;
 }
} cols[N];
void blocksig(){
 mt19937_64 g(753);
 for(int j=0;j<n;j++){
    g.seed(753);    auto &v=cols[j];v=Sig{};
    for(int i=0;i<n;i++){
       int x=B[i][j]+4*(i==j);
       v.exact+=g()*Q[i][j];
       v.a0+=int(g()%35)*x;v.a1+=int(g()%35)*x;
       v.b0+=int(g()%32)*U[i][j];v.b1+=int(g()%32)*U[i][j];
    }
    v.a0=mod(v.a0,35);v.a1=mod(v.a1,35);v.b0&=31;v.b1&=31;
 }
}

struct Entry{uint64_t key;array<int,8> v;};
// Degree lists whose high part is short can use all the linear
// congruences at once, before the last divisibility checks.
void short_list(){
    const int split=(n+1)/2;
    vector<Entry> table;
    auto search=[&](auto &&search,int i,int end,int c,Sig W)->void{
        if(i==end){
            if(!c && end==n)return;
            if(end==split){
                Entry e{};e.key=W.hash(-1);
                for(int j=0;j<split;j++)e.v[j]=r[j];
                table.push_back(e);return;
            }
            auto u=W.hash(1);
            for(auto it=lower_bound(table.begin(),table.end(),u,[](auto &t,auto v){return t.key<v;});
                    it!=table.end()&&it->key==u;it++){
                for(int j=0;j<split;j++)r[j]=it->v[j];
                bool pass=true;
                for(int j=m;j<n;j++){
                    int v=dot(B[j])-4*r[j];
                    if((v+8*r[j])%35||(!Q[j][j]&&v%(16*r[j]))){pass=false;break;}
                }
                if(pass)endit();
            }
            return;
        }
        for(int x:(i<m?AL:AH)){
            if(!i&&x<0)continue;
            int u=c|(i<m?0:color(x));
            if(!u&&i+1==n)continue;
            r[i]=x;
            Sig z=W;z.add(cols[i],x);search(search,i+1,end,u,z);
        }
    };
    assert(split<=m);
    search(search,0,split,0,Sig{});
    sort(table.begin(),table.end(),[](auto&a,auto&b){return a.key<b.key;});
    search(search,split,n,0,Sig{});
}

void lows(int a){
    if(a<m){
        for(int x:AL){
            if(!a&&x<0)continue;
            bool valid=true;
            for(int i=0;i<a;i++)if(sgn[a][i]&&x!=sgn[a][i]*r[i])valid=false;
            if(valid){r[a]=x;lows(a+1);}
        }
        return;
    }
    cnt[0]++;
    int u=0,v=0;
    for(int i=0;i<m;i++){
       if(r[i]%5)u|=1<<i;if(r[i]%7)v|=1<<i;
       for(int j=0;j<i;j++)if(sgn[i][j]&&r[i]!=sgn[i][j]*r[j])return;
    }
    if(!stage[u][v])return;
    
    for(int i=0;i<ne;i++)if(!e[i].start())return;
    int avail=0;
    for(int a=0;a<ne;a++){
        auto &E=C[a];
        int i=E.i=e[a].i,j=E.j=e[a].j;
        int ni=dot(B[i],0,m),nj=j<0?0:dot(B[j],0,m);
        E.c=0;E.opts.clear();
        for(auto [x,y,c]:*e[a].opt){
            if(!c&&h==1+(j>=0))continue;
            int v=ni+(B[i][i]-4)*x+(j<0?0:B[i][j]*y);
            if(!Q[i][i]&&v%(16*x))continue;
            if(j>=0){
                int u=nj+(B[j][j]-4)*y+B[j][i]*x;
                if(!Q[j][j]&&u%(16*y))continue;
            }
            E.c|=c;E.opts.push_back({x,y,c});
        }
        if(E.opts.empty())return;
        avail|=E.c;
    }
    if(!avail)return;
    sort(C,C+ne,[](auto &a,auto &b){return a.opts.size()<b.opts.size();});
    
    cnt[1]++;
    stagego(0,u,v,0,::all^low);
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    for(int x=-3675;x<=3675;x+=2)if(3675%x==0&&abs(x)>1){
        if(abs(x)>3)AH.push_back(2*x);
        if(abs(x)>9&&abs(x)!=25&&abs(x)!=49)AL.push_back(x);
    }
    while(cin>>k>>m>>h){
        n=m+h;assert(n<N);
        for(int i=0;i<n;i++)cin>>w[i];
        for(auto A:{B,Q,U})for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>A[i][j];
        fill_n(cnt,7,0);
        ne=0;for(int i=m;i<n;){
            int j=i+1<n&&B[i][i+1]?i+1:-1;
            for(int l=i+1;l<n;l++)assert(!B[i][l]||l==j);
            e[ne++].init(i,j);i+=j<0?1:2;
        }
        prepare();if(both){blocksig();if((n<=7&&m>=h)||(m==5&&h==3))short_list();else lows(0);}
        cerr<<k<<' '<<m<<' '<<h<<"  ";for(int j=0;j<=4;j++)cerr<<cnt[j]<<' ';cerr<<'\n';
        if(k%50==0)cout<<flush;
    }
}

