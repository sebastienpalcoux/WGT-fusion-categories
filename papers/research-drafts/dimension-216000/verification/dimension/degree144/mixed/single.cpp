
#include <bits/stdc++.h>
using namespace std;
constexpr int N=20;
using vi=vector<int>;
int n,m,h,k,r[N],w[N],Q[N][N],B[N][N],U[N][N];
int dot(int row[N],int j=0,int b=0){
    int y=0;for(int i=j;i<(b?b:n);i++)y+=row[i]*r[i];return y;
}
vi AH,AL;constexpr int task=0; // require at least one of the four distinguished degrees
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
            int fi=(708-B[i][i])*x-(j<0?0:B[i][j]*y);
            int fj=j<0?0:(708-B[j][j])*y-B[j][i]*x;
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
struct Choices{vector<Opt> opts;int i,j,c,w,avail;}; Choices C[N];
long long cnt[7];
int mod(int a,int L){a%=L;return a<0?a+L:a;}
bool odd(int p){
    // z = (B-4I)r/32 + Q t/32, t integral at p.
    // 8z = r mod 35 already satisfied by t=0. Enforce at all positions
    // where p | r stronger 0 modulo (r)_p, p=3 without 8z=r requirement.
    int L=p==3?3:p*p, t[N][N+1],b=0;
    for(int i=0;i<n;i++){
        int d=gcd(r[i],L);if(p!=3)d=max(p,d);
        if(d==1)continue;
        if(!Q[i][i]){
            if(r[i]%p==0 && dots[i]%d)return false;
            continue;
        }
        // requested rhs for 32z ≡ 4r if d=p,p!=3; ≡0 otherwise.
        int y=mod((p!=3&&d==p?4*r[i]:0)-dots[i],d);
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
void endit(){
 cnt[2]++;
 for(int i=0;i<n;i++){
    int v=dot(B[i])-4*r[i];dots[i]=v;
    if(i<m){
       if((v-4*r[i])%35)return;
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
void go(int a,int c,int left){
 if(a==ne){
    if((c&task)==task&&c)endit();
    return;
 }
 if((C[a].avail|c)!=(C[a].avail|c|task))return;
 auto &E=C[a];int i=E.i,j=E.j;
 left-=1+(j>=0);
 for(auto [x,y,c0]:E.opts){
    if(__builtin_popcount(task&~(c|c0))>left)continue;
    r[i]=x;if(j>=0)r[j]=y;
    if(!Q[i][i]&&(dot(B[i])-4*x)%(16*x))continue;
    if(j>=0&&!Q[j][j]&&(dot(B[j])-4*y)%(16*y))continue;
    go(a+1,c|c0,left);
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
       int x=B[i][j]-8*(i==j);
       v.exact+=g()*Q[i][j];
       v.a0+=int(g()%35)*x;v.a1+=int(g()%35)*x;
       v.b0+=int(g()%32)*U[i][j];v.b1+=int(g()%32)*U[i][j];
    }
    v.a0=mod(v.a0,35);v.a1=mod(v.a1,35);v.b0&=31;v.b1&=31;
 }
}
struct Entry{
 uint64_t key;
 array<int,8> v;
 int c;
};
void mitm(){
 long long L=1,R=1;int l=0,rh=ne;
 static int S[N];
 for(int i=ne-1;i>=0;i--){
    if(L<=R){L*=C[i].opts.size();S[l++]=i;}
    else {R*=C[i].opts.size();S[--rh]=i;}
 }
 if(ne==1||L*R<=100){go(0,0,h);return;}
 static vector<Entry> table;
 table.clear();
 Sig base{};
 for(int i=0;i<m;i++)base.add(cols[i],r[i]);
 auto build=[&](auto &&build,int i,int c,Sig W)->void{
    if(i==ne){
       Entry e;e.key=W.hash(-1);e.c=c;
       for(int j=0;j<h;j++)e.v[j]=r[j+m];
       table.push_back(e);return;
    }
    auto &E=C[S[i]];
    for(auto [x,y,v]:E.opts){
       Sig z=W;z.add(cols[E.i],x);r[E.i]=x;
       if(E.j>=0){z.add(cols[E.j],y);r[E.j]=y;}
       build(build,i+1,c|v,z);
    }
 };
 build(build,l,0,Sig{});
 sort(table.begin(),table.end(),[](auto&a,auto&b){return a.key<b.key;});
 auto seek=[&](auto &&seek,int i,int c,Sig W)->void{
    if(i==l){
        auto u=W.hash(1);
        for(auto it=lower_bound(table.begin(),table.end(),u,[](auto&a,auto v){return a.key<v;});it!=table.end()&&it->key==u;it++){
            if(task?((c|it->c)&task)!=task:!(c|it->c))continue;
            for(int j=l;j<ne;j++){
               auto &E=C[S[j]];r[E.i]=it->v[E.i-m];if(E.j>=0)r[E.j]=it->v[E.j-m];
            }
            endit();
        }
        return;
    }
    auto &E=C[S[i]];
    for(auto [x,y,v]:E.opts){
       Sig z=W;z.add(cols[E.i],x);r[E.i]=x;
       if(E.j>=0){z.add(cols[E.j],y);r[E.j]=y;}
       seek(seek,i+1,c|v,z);
    }
 };
 seek(seek,0,0,base);
}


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
                    if((v-4*r[j])%35||(!Q[j][j]&&v%(16*r[j]))){pass=false;break;}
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
            r[a]=x;lows(a+1);
        }
        return;
    }
    cnt[0]++;
    for(int i=0;i<ne;i++)if(!e[i].start())return;
    int all=0;
    for(int a=0;a<ne;a++){
        auto &E=C[a];
        int i=E.i=e[a].i,j=E.j=e[a].j;
        int ni=dot(B[i],0,m),nj=j<0?0:dot(B[j],0,m);
        E.c=0;E.opts.clear();
        for(auto [x,y,c]:*e[a].opt){
            if(__builtin_popcount(task&~c)>h-1-(j>=0))continue;
            int v=ni+(B[i][i]-4)*x+(j<0?0:B[i][j]*y);
            if(!Q[i][i]&&v%(16*x))continue;
            if(j>=0){
                int u=nj+(B[j][j]-4)*y+B[j][i]*x;
                if(!Q[j][j]&&u%(16*y))continue;
            }
            E.c|=c;E.opts.push_back({x,y,c});
        }
        if(E.opts.empty())return;
        all|=E.c;
    }
    if((all&task)!=task||!all)return;
    sort(C,C+ne,[](auto &a,auto &b){return a.opts.size()<b.opts.size();});
    all=0;for(int a=ne-1;a>=0;a--)C[a].avail=(all|=C[a].c);
    cnt[1]++;
    mitm();
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    for(int x=-3675;x<=3675;x+=2)if(3675%x==0&&abs(x)>1){
        AH.push_back(2*x);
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
        blocksig();
        if((n<=7&&m>=h)||(m==5&&h==3))short_list();else lows(0);
        cerr<<k<<' '<<m<<' '<<h<<"  ";for(int j=0;j<=4;j++)cerr<<cnt[j]<<' ';cerr<<'\n';
        if(k%50==0)cout<<flush;
    }
}

