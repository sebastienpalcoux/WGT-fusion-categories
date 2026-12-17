
#include <bits/stdc++.h>
using namespace std;
using vec=array<int,8>;
using vv=vector<vec>;
vec av,full[8],d;
int r,k,n;
vector<int> H[8];vec z, m, a,F[8],J[8],A[8],Q[8],G[8];
int dot(const vec& u,const vec& v){
 int x=0;for(int i=0;i<n;i++)x+=m[i]*u[i]*v[i];return x;
}
long long counts[10];
unordered_map<int,vv> cache;
const vv& rows(int i){
 int w=m[i],id=i+8*(r+8*(d[0]+2*d[1]));
 for(int j=0;j<8;j++)id=id*4+(j<n?1+__builtin_ctz(m[j]):0);
 auto [it,b]=cache.try_emplace(id);
 auto& v=it->second;
 if(!b)return v;
 vec u{};
 auto visit=[&](auto &&visit,int j,int slack)->void {
    if(j==n){
        for(int b:{0,1})if(dot(u,F[b])!=4*(1-d[b])*F[b][i])return;
        v.push_back(u);return;
    }
    int t=m[j];
    for(int x=-6;x<=8;x++){
        if(!(x&1)&&(w==1||t==1))continue;
        int q=i==j?(w*x-2)*(w*x-2):w*t*x*x;
        if(q>slack)continue;
        u[j]=x;visit(visit,j+1,slack-q);
    }
 };
 visit(visit,0,36-4*r*w);
 return v;
}
vv choices[8];
void endjob(){
 counts[4]++;
 // A m Q=0, Q m a=0
 for(int i=0;i<n;i++){
   if(dot(Q[i],a))return;
   for(int j=0;j<n;j++)if(dot(A[i],Q[j]))return;
 }
 counts[5]++;
 auto visit=[&](auto &&visit,int j)->void{
  if(j<r){for(int x:H[j]){z[j]=x;visit(visit,j+1);}return;}
  counts[6]++;
  for(int i=0;i<n;i++)if(!Q[i][i]){
    int x=dot(A[i],a)-4*a[i];
    for(int b=0;b<r;b++)x+=4*F[b][i]*z[b];
    if(x%(32*a[i]))return;
  }
  counts[7]++;
  cout<<k<<' '<<n<<' '<<r;
  for(int i=0;i<n;i++)cout<<' '<<m[i];
  for(int i=0;i<n;i++)cout<<' '<<a[i];
  for(int b=0;b<r;b++)cout<<' '<<z[b];
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)cout<<' '<<A[i][j];
  for(int b=0;b<r;b++){cout<<' '<<d[b];for(int i=0;i<n;i++)cout<<' '<<F[b][i];}
  cout<<'\n';
 };
 visit(visit,0);
}
void fillrows(int i){
 if(i==n){endjob();return;}
 for(const auto &u:choices[i]){
    bool ok=true;
    for(int j=0;j<i;j++)if(u[j]!=A[j][i]){ok=false;break;}
    if(!ok)continue;
    A[i]=u;
    int s=Q[i][i]=32/m[i]+4*u[i]-dot(u,u)-4*r;
    assert(s>=0);int c=m[i]*s*s;
    for(int j=0;j<i;j++){
       int v=Q[j][i]=Q[i][j]=4*u[j]-dot(u,A[j])-4*G[i][j];
       if(v*v>s*Q[j][j]){ok=false; break;}c+=m[j]*v*v;
    }
    if(!ok||c>32*s)continue;
    fillrows(i+1);
 }
}
void solve(){
 counts[1]++;
 for(int i=0;i<n;i++){
    for(int j=0;j<n;j++){
       G[i][j]=0;
       for(int b=0;b<r;b++)G[i][j]+=F[b][i]*F[b][j];
    }
    int constant=-8*a[i];
    for(int b=0;b<r;b++)constant+=4*F[b][i]*H[b][0];
    auto &c=choices[i];c.clear();
    for(auto &u:rows(i)){
       int v=dot(u,a)+constant;
       if(v%35)continue;
       bool good=true;
       for(int b=2;b<r;b++)if(dot(u,F[b])!=4*(1-d[b])*F[b][i]){good=false;break;}
       if(good)c.push_back(u);
    }
    if(c.empty())return;
 }
 counts[2]++;
 fillrows(0);
}
void start(){
 counts[0]++;
 // indistinguishable original columns have same a,F, orbit sizes may be sorted.
 int L[8];iota(L,L+8,0);
 auto key=[&](int i){
   int t=av[i];
   for(int b=0;b<r;b++)t=2*t+(full[b][i]==1);
   return t;
 };
 auto less=[&](int i,int j){return pair(-full[1][i],key(i))<pair(-full[1][j],key(j));};
 sort(L,L+8,less);
 auto visit=[&](auto &&visit,int p,int j,int t)->void{
   if(p==8){ if(t>=2){n=j;solve();}return; }
   int i=L[p];int b=1;
   if(p&&key(L[p-1])==key(i))b=m[j-1];
   for(;p+b<=8&&4*r*b<=36;b*=2){
      if(key(L[p+b-1])!=key(i))break;
      m[j]=b;a[j]=av[i];for(int l=0;l<r;l++)F[l][j]=full[l][i];
      visit(visit,p+b,j+1,t+(b==1));
   }
 };
 visit(visit,0,0,0);
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 while(cin>>r){
    for(int &x:av)cin>>x;
    for(int i=0;i<r;i++){
       cin>>d[i];for(int &x:full[i])cin>>x;
       int w;cin>>w;H[i].resize(w);for(int &x:H[i])cin>>x;
    }
    start();k++;
    if(k%5000==0){for(auto x:counts)cerr<<x<<' ';cerr<<'\n';}
 }
 for(auto x:counts)cerr<<x<<' ';cerr<<'\n';
}

