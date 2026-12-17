
#include <bits/stdc++.h>
using namespace std;
constexpr int N=20;
using vi=vector<int>;
int n,m,h,k,r[N],w[N],Q[N][N],B[N][N],U[N][N];
int dot(int row[N],int j=0,int b=0){
    int y=0;for(int i=j;i<(b?b:n);i++)y+=row[i]*r[i];return y;
}
vi AH,AL;constexpr int task=3;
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
            // 708 = 4 modulo 32 and 8 modulo 35.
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
    if((c&task)==task)endit();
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
    if((all&task)!=task)return;
    sort(C,C+ne,[](auto &a,auto &b){return a.opts.size()<b.opts.size();});
    all=0;for(int a=ne-1;a>=0;a--)C[a].avail=(all|=C[a].c);
    cnt[1]++;
    go(0,0,h);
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
        lows(0);
        cerr<<k<<' '<<m<<' '<<h<<"  ";for(int j=0;j<=4;j++)cerr<<cnt[j]<<' ';cerr<<'\n';
        if(k%50==0)cout<<flush;
    }
}

