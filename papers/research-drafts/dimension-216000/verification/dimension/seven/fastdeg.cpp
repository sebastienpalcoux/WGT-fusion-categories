// Degree and complementary-column equations in the positive table.
// Compile as C++17. The input is stdout of gram8.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
constexpr int N=48,H=16;
using row=array<int,N>;
using rhs=array<int,H>;
using i64=long long;
long long tasks[H],passed[H],entries[H];
int n,p,a,no,ne,nr;
int m[H],k[H],x[H],z[H],R[H][H],d[H],modvec[H];
int cc[H],dd[N];
int t[N],kv[N],h[N],v[N][H],T[H][N],b[H],d0[N],dg[N];
int dchosen[N],vchosen[N],cvalue[N],c[H];
i64 sq;

struct Variable{
 vector<int> D;
 int id,previous;
};
Variable V[N];
int posmod(int a,int b){return (a%b+b)%b;}
int inv(int a,int m){
 assert(gcd(a,m)==1);
 int r=1;while(posmod(a*r,m)!=1)++r;
 return r;
}
int oddpart(int a){return abs(a)/(abs(a)&-abs(a));}
// Row zero is the vacuum. Rows 1,...,n are the marked rows
// divided by four. T is their unknown-degree part, b the contribution
// from the known degrees. A degree on a residual orbit has 2-part h.
bool getprofile(){
 if(!(cin>>n>>p>>a>>no>>ne))return false;
 nr=no+ne;assert(n+1<=H && nr<N);
 b[0]=a;sq=1;modvec[0]=256;
 for(int i=1;i<=n;i++){
  cin>>m[i]>>k[i]>>x[i]>>z[i];
  for(int j=1;j<=n;j++)cin>>R[i][j];
  d[i]=abs(x[i])==1?-108*x[i]:18*x[i];
  assert((d[i]/4-x[i])%7==0);
  sq+=m[i]*d[i]*d[i];b[0]+=4*m[i]*k[i]*d[i];modvec[i]=16*abs(d[i]);
 }
 for(int i=1;i<=n;i++){
  b[i]=k[i];
  for(int j=1;j<=n;j++)b[i]+=2*R[i][j]*d[j];
 }
 for(int j=0;j<nr;j++){
  cin>>t[j]>>kv[j];h[j]=abs(kv[j])&-abs(kv[j]);
  assert(h[j]<=4 && (h[j]==1)==(j<no));
  T[0][j]=t[j]*kv[j];
  for(int i=1;i<=n;i++){
   cin>>v[j][i];
   assert((t[j]*v[j][i])%m[i]==0);
   T[i][j]=t[j]*v[j][i]/m[i];
  }
 }
 return true;
}
bool identical(int j,int r){
 if(t[j]!=t[r] || kv[j]!=kv[r])return false;
 for(int i=1;i<=n;i++)if(v[j][i]!=v[r][i])return false;
 return true;
}
bool makevars(){
 static const int pow3[]={1,3,9,27};
 for(int j=0;j<nr;j++){
  vector<int> D;
  int last=3;
  for(int l=(h[j]==1);l<=last;++l)
   for(int f:{7,49,343}){
    
    int d=h[j]*pow3[l]*f;
    D.push_back(d);D.push_back(-d);
   }
  if(h[j]==4){
   for(int d:{36,108}){
    D.push_back(d);D.push_back(-d);
   }
  }
  V[j].id=j;V[j].D=move(D);
 }
 for(int i=1;i<=n;i++){
  // Only the even unmarked orbits can contribute here modulo three.
  int sole=-1;
  for(int j=no;j<nr;j++)if(T[i][j]){
   if(sole!=-1){sole=-2;break;}sole=j;
  }
  if(sole>=0){
   auto &D=V[sole].D;
   D.erase(remove_if(D.begin(),D.end(),[&](int u){return (T[i][sole]*u+b[i])%3!=0;}),D.end());
   if(D.empty())return false;
  }
 }
 for(int j=0;j<nr;j++){
  auto &list=V[j].D;
  list.erase(remove_if(list.begin(),list.end(),[&](int u){return (u-dd[j])%7!=0;}),list.end());
  if(V[j].D.empty())return false;
  int u=V[j].D[0],g=0;
  for(int v:V[j].D)g=gcd(g,v-u);
  d0[j]=u;dg[j]=g;
 }
 return true;
}
struct Pivot{
 int modvec=1;
 int b=0;
 row a={};
};
using Plan=array<Pivot,N>;
Plan P1,P2;
// Eliminate backwards over Z/mod Z. Each unknown d_j has been
// parametrized by d0[j]+dg[j]*u_j before modular elimination.
bool setup(Plan &P,int mod){
 row A[H]={};
 int d[H]={};
 for(int i=0;i<=n;i++){
  int scale=mod/gcd(mod,modvec[i]);
  int u=b[i];
  for(int j=0;j<nr;j++){
   int id=V[j].id;
   A[i][j]=posmod(scale*T[i][id]*dg[id],mod);
   u+=T[i][id]*d0[id];
  }
  d[i]=posmod(-scale*u,mod);
 }
 for(int j=nr-1;j>=0;j--){
  int g=mod,piv=-1;
  for(int i=0;i<=n;i++){
   int v=gcd(A[i][j],mod);
   if(v<g)g=v,piv=i;
  }
  auto &r=P[j];
  r.modvec=mod/g;
  if(piv<0){r.b=0;r.a={};continue;}
  int f=inv(A[piv][j]/g,mod/g);
  for(int l=0;l<=j;l++)A[piv][l]=posmod(f*A[piv][l],mod);
  d[piv]=posmod(f*d[piv],mod);
  assert(A[piv][j]==g);
  r.b=d[piv];
  for(int l=0;l<j;l++)r.a[l]=-A[piv][l];
  for(int ii=0;ii<=n;ii++){
   int i=ii==n?piv:ii==piv?n:ii;
   int u=i==piv?1-mod/g:A[i][j]/g;
   for(int l=0;l<j;l++)A[i][l]=posmod(A[i][l]-u*A[piv][l],mod);
   d[i]=posmod(d[i]-u*d[piv],mod);
  }
  // Process the pivot row last. Its new multiplier mod/g imposes
  // precisely the solvability condition for the eliminated variable.
 }
 for(int i=0;i<=n;i++)if(d[i])return false;
 return true;
}
int res(const Pivot &p,int j,int mod){
 if(p.modvec==1)return 0;
 int u=p.b;
 for(int i=0;i<j;i++)u+=p.a[i]*vchosen[i];
 int g=mod/p.modvec;
 assert(u%g==0);
 return posmod(u/g,p.modvec);
}
void testC(i64 D){
 assert(D<=21956126976LL);
 ++passed[n];
 rhs y={};
 i64 S=D/256;
 for(int i=0;i<=n;i++){
  int x=b[i];
  for(int j=0;j<nr;j++)x+=T[i][j]*dchosen[j];
  assert(x%modvec[i]==0);
  c[i]=x/(i?64:256);assert((c[i]-cc[i])%7==0);
  S-=i64(i?m[i]:1)*c[i]*c[i];
 }
 int vacuum=1-a*c[0];
 for(int i=1;i<=n;i++)vacuum-=4*m[i]*k[i]*c[i];
 assert(S>0);
 cout<<"norm "<<S<<" residual odd parts";
 for(int j=0;j<nr;j++){
   int r=oddpart(dchosen[j]);
   if(i64(r)*r<=S){
     for(int b=0;b<t[j];b++)cout<<" "<<r;
   }
 }
 if(S==12544)cout<<" vacuum shortfall "<<vacuum;
 cout<<"\n";
}

// Candidate lists by the two residues of a variable.
int possible[N][6912][32];
void fill(int r,i64 D){

 if(r==nr){
  ++entries[n];
  if(D%256==0)testC(D);
  return;
 }
 int u=res(P1[r],r,256),v=res(P2[r],r,27);
 int *opt=possible[r][u*P2[r].modvec+v];
 int j=V[r].id,g=dg[j],b=d0[j];
 for(int w=1;w<=opt[0];w++){
  int h=opt[w],d=b+g*h;
  if(V[r].previous>=0 && d<dchosen[V[r].previous])continue;
  vchosen[r]=h;dchosen[j]=d;
  fill(r+1,D+i64(t[j])*d*d);
 }
}
bool run(){
 if(!makevars())return false;
 stable_sort(V,V+nr,[](auto const &v,auto const &w){return v.D.size()<w.D.size();});
 if(!setup(P1,256) || !setup(P2,27))return false;
 for(int r=0;r<nr;r++){
  auto &var=V[r];var.previous=-1;
  for(int l=r-1;l>=0;l--)
   if(identical(var.id,V[l].id) && var.D==V[l].D){var.previous=V[l].id;break;}
  int j=var.id;
  int m=P1[r].modvec,s=P2[r].modvec;
  for(int i=0;i<m*s;i++)possible[r][i][0]=0;
  for(int d:var.D){
   int u=dg[j]?(d-d0[j])/dg[j]:0;
   int *opt=possible[r][posmod(u,m)*s+posmod(u,s)];
   assert(opt[0]<31);
   opt[++opt[0]]=u;
  }
 }

 fill(0,sq);
 return true;
}

using Form=array<int,H+1>;
Form part[N+H];
long long affinecount[H],livecount[H];
void search7(int r){
 if(r<0){
  ++affinecount[n];
  for(int j=0;j<nr;j++){
   int u=kv[j]*cc[0];for(int i=1;i<=n;i++)u+=4*v[j][i]*cc[i];
   dd[j]=posmod(u,7);
   if(j<no && dd[j])return;
   if(h[j]==2 && dd[j])return;
   for(int l=0;l<j;l++)if(identical(j,l) && dd[l]>dd[j])return;
  }
  ++livecount[n];
  run();
  return;
 }
 if(part[r][r]==0){
  for(int u=0;u<7;u++){cc[r]=u;search7(r-1);}
 }else{
  int u=part[r][n+1];
  for(int j=r+1;j<=n;j++)u-=cc[j]*part[r][j];
  cc[r]=posmod(u,7);search7(r-1);
 }
}
void system7(){
 vector<Form> rows;
 Form first={};first[0]=a;first[n+1]=1;
 for(int j=1;j<=n;j++)first[j]=4*m[j]*k[j];
 rows.push_back(first);
 for(int i=1;i<=n;i++){
  Form line={};line[0]=4*k[i];line[n+1]=d[i];
  for(int j=1;j<=n;j++)line[j]=8*R[i][j];
  rows.push_back(line);
 }
 for(int l=0;l<nr;l++)if(l<no || (h[l]==2)){
  Form line={};line[0]=kv[l];
  for(int i=1;i<=n;i++)line[i]=4*v[l][i];
  rows.push_back(line);
 }
 // one extra entry for the augmented column
 assert(n+1<=H);
 for(int i=0;i<=n;i++)part[i]={};
 for(auto line:rows){
  int i=0;
  for(;i<=n;i++){
   if(line[i]%7==0)continue;
   if(!part[i][i]){
    int f=inv(line[i],7);
    for(int l=i;l<=n+1;l++)part[i][l]=posmod(line[l]*f,7);
    break;
   }
   int w=line[i];
   for(int l=i;l<=n+1;l++)line[l]=posmod(line[l]-w*part[i][l],7);
  }
  if(i==n+1)assert(line[i]%7==0);
 }
 search7(n);
}

int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 while(getprofile()){
  assert(cin);
  ++tasks[n];
  system7();
 }
 int status=0;
 cout<<"orbits systems congruences norm256\n";
 for(int j=1;j<H;j++)if(tasks[j]){
  cout<<j<<" "<<tasks[j]<<" "<<entries[j]<<" "<<passed[j]<<"\n";
  
 }
 return status;
}
