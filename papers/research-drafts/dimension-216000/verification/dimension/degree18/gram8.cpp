// Orbit Gram equations in the positive table. C++17, no libraries.
// Input from positive8.py. Send stdout to the degree test.
// Omit all non-program output from this pipe.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;
constexpr int N=16, B=64;
using row=array<int,N>;
long long systems[N]={}, output[N]={};
// 0: no eigenvector test, 1: exclude singleton low partners,
// 2: exclude every low partner. A low partner has 2-valuation one.
int gf;
int n,a,p,m[N],k[N],x[N],z[N],R[N][N],RR[N][N],G[N],Q;
int no,ne,sumodd,countfixed;
// Residual orbits J[0],...,J[no+ne-1]. The odd ones come first.
// t is the orbit size, v[i] the entry of the column on marked orbit i,
// divided by four and summed over i. On an even orbit cost is the
// diagonal contribution of the contacts already made.
struct col {
 int t=0,cost=0;
 row v={};
};
col J[B];
row H[N];
bool equals(int j,int h,int stop){
 if(j<0 || h<0 || (j<no)!=(h<no) || J[j].t!=J[h].t)return false;
 for(int i=0;i<stop;++i)if(J[j].v[i]!=J[h].v[i])return false;
 return true;
}
void fillrow(int i);
uint64_t witness[N];
bool twins[N][N];
uint64_t signature(int prefix,int i) {
 // An integer invariant of the given ordered rows, independent of
 // signs and order on the residual orbits. Collisions are harmless.
 uint64_t s=0;
 for(int j=0;j<no+ne;j++){
  auto &v=J[j].v;
  uint64_t h=0;
  for(int l=0;l<prefix;l++)h=131*h+v[l];
  h=131*h+v[i];
  uint64_t g=h*h;
  s+=g*(g+static_cast<uint64_t>(J[j].t+(j<no?40:80)))*0x9e3779b97f4a7c15ULL;
 }
 return s;
}
// A transposition symmetry and lower bounds on the vacuum cost.
bool extend(int i) {
 for(int j=0;j<i;j++) if(twins[j][i] && signature(j,i)<witness[j]) return false;
 witness[i]=signature(i,i);
 int cost=sumodd-1;
 for(int j=no;j<no+ne;j++)cost+=4*J[j].t;
 if(cost>Q)return false;
 if(gf){
  for(int r=0;r<=i;r++)if(k[r]==1){
   bool seen=false,cheap=false;
   for(int j=no;j<no+ne;j++)if(J[j].v[r]){
    int t=J[j].t,h=J[j].cost;
    int v=(t==1?sumodd:t*countfixed);
    if(v+4*h<=16)seen=true;
    if(gf==1 && t%2==0 && v+16*h<=64)cheap=true;
   }
   if(!seen && !cheap)return false;
   if(!cheap)cost+=4*m[r];
  }
 }
 return cost<=Q;
}
// Solvability of the partner equations over F_3.
bool cert(int nr, const int* vals){
 int B[N][64]={};
 for(int i=0;i<n;i++){
  for(int j=no;j<nr;j++){
   if(gf && (gf==2 || J[j].t%2==1) && vals[j]%4)continue;
   B[i][j]=((J[j].v[i]*J[j].t/(2*m[i]))%3+3)%3;
  }
  B[i][nr]=k[i]%3;
 }
 int l=0;
 for(int j=no;j<nr;j++){
  int f=l;
  while(f<n && !B[f][j])++f;
  if(f==n)continue;
  swap(B[l],B[f]);
  for(int i=l+1;i<n;i++)if(B[i][j]){
   int z=B[i][j]*B[l][j];
   for(int h=j;h<=nr;h++)B[i][h]=(B[i][h]+12-z*B[l][h])%3;
  }
  l++;
 }
 for(int i=l;i<n;i++)if(B[i][nr])return false;
 return true;
}
void emit(int nr,const int* vals){
 if(!cert(nr,vals))return;
 ++output[n];
 cout<<n<<" "<<p<<" "<<a<<" "<<no<<" "<<nr-no<<"\n";
 for(int i=0;i<n;++i){
  cout<<m[i]<<" "<<k[i]<<" "<<x[i]<<" "<<z[i];
  for(int j=0;j<n;++j)cout<<" "<<R[i][j];
  cout<<"\n";
 }
 for(int j=0;j<nr;++j){
  cout<<J[j].t<<" "<<vals[j];
  for(int i=0;i<n;++i)cout<<" "<<J[j].v[i];
  cout<<"\n";
 }
}
// Complete the vacuum row. minq and maxval are tail estimates for
// the sum of squares and absolute linear contributions, respectively.
void testvac(){
 int nr=no+ne,vals[B]={};
 vector<int> choices[B];
 int obs[B][N]={};
 row maxval[B+1]={};
 int minq[B+1]={};
 for(int j=nr-1;j>=0;--j){
  auto &[t,c,v]=J[j];
  int r=0,s=0;bool any=false;
  for(int i=0;i<n;++i){
   obs[j][i]=t*v[i];
   r+=v[i]*x[i];s+=v[i]*z[i];
   if(v[i])any=true;
  }
  if((s-p*r)%5)return;
  for(int h=-15;h<=15;h++){
   if(!any && h<0)continue;
   if(!h || h*h*t>Q || (h+r)%5)continue;
   if(j<no){
    if(h%2==0)continue;
   }else{
    if(h%2 || h%8==0)continue;
    int g=(h%4==0)?4:2,d=h/g;
    int limit=256/(g*g),mult=16/(g*g);
    if(t*(d*d+countfixed-1)+4*mult*c>limit)continue;
    if(t==1 && d*d+sumodd-1+4*mult*c>limit)continue;
   }
   choices[j].push_back(h);
  }
  if(choices[j].empty())return;
  int lo=16,hi=0;
  for(int u:choices[j])lo=min(lo,abs(u)),hi=max(hi,abs(u));
  minq[j]=minq[j+1]+t*lo*lo;
  if(minq[j]>Q)return;
  for(int i=0;i<n;i++)maxval[j][i]=maxval[j+1][i]+hi*abs(obs[j][i]);
 }
 if(gf)for(int i=0;i<n;i++)if(k[i]==1){
  bool ok=false;
  for(int j=no;j<nr;j++)if(J[j].v[i])
   for(int z:choices[j])if(!(z%4) || (gf==1 && J[j].t%2==0))ok=true;
  if(!ok)return;
 }
 row gr={};copy(G,G+n,gr.begin());
 auto rec=[&](auto &&f,int j,int q,row g)->void{
  if(q<minq[j])return;
  for(int i=0;i<n;i++)if(abs(g[i])>maxval[j][i])return;
  if(j==nr){
   if(q==0)emit(nr,vals);
   return;
  }
  for(int v:choices[j]){
   if(equals(j-1,j,n) && v<vals[j-1])continue;
   int u=q-v*v*J[j].t;
   if(u<minq[j+1])continue;
   row gg=g;
   for(int i=0;i<n;i++)gg[i]-=obs[j][i]*v;
   vals[j]=v;
   f(f,j+1,u,gg);
  }
 };
 rec(rec,0,Q,gr);
}
// An even orbit with no contact must have vacuum entry of magnitude 10.
void complete(){
 int old=ne;
 testvac();
 if(Q>=100+sumodd-1){
  J[no+old]=col{1};
  ne=old+1;
  testvac();
  if(Q>=200+sumodd-1){
   J[no+old+1]=col{1};
   ne=old+2;testvac();
   ne=old+1;
   J[no+old]=col{2};testvac();
  }
  ne=old;
 }
}
// New even orbits have first nonzero entry positive and sizes sorted.
void insertnew(int i,int rem,int first,int weight){
 if(!rem){
  H[i][i]=weight;
  if(extend(i))fillrow(i+1);
  return;
 }
 int j=no+ne;
 assert(j<B);
 for(int t=first;t<=2*m[i];t*=2){
  int d=max(t,m[i])/min(t,m[i]);
  if(d>rem)continue;
  J[j]=col{t,d};
  J[j].v[i]=2*max(1,m[i]/t);
  ++ne;
  insertnew(i,rem-d,t,weight);
  --ne;
 }
}
// Try contacts with old even orbits before introducing new ones.
// c is the part of the cross products still to be supplied.
void existing(int i,int j,int rem,row c,int weight){
 int cells=0;
 for(int h=0;h<i;h++)if(c[h]){
  if(abs(c[h])>rem*2)return;
  ++cells;
 }
 if(!cells)insertnew(i,rem,max(1,m[i]/2),weight);
 if(!rem || cells>rem*2)return;
 for(int l=j;l<no+ne;l++){
  auto &Y=J[l];
  int t=Y.t;
  int d=max(t,m[i])/min(t,m[i]);
  if(d>rem || d+Y.cost>3)continue;
  for(int s:{-1,1}){
   int b=2*s*max(1,m[i]/t);
   bool allowed=true;
   // Orbit columns agreeing on the prefix are interchangeable.
   for(int h=l-1;h>=no && equals(h,l,i);--h){
    int r=J[h].v[i];
    // Prefer a nonzero value before a zero, then sort signs.
    if(!r || r>b){allowed=false;break;}
   }
   if(!allowed)continue;
   row r=c;
   for(int h=0;h<i;h++){
    if(k[h]==1 && k[i]==1 && H[h][h]==1 && weight==1 && Y.v[h]*s<0)allowed=false;
    r[h]-=s*max(1,t/m[i])*(Y.v[h]/2);
   }
   if(!allowed)continue;
   Y.v[i]=b;
   Y.cost+=d;
   existing(i,l+1,rem-d,r,weight);
   Y.cost-=d;
   Y.v[i]=0;
  }
 }
}
// Insert the entries of one marked row against all odd orbits, with
// its remaining squared norm as budget. Then compute the even products.
void chooseodd(int i,int j,int rem){
 if(j==no){
  if(rem%4)return;
  rem/=4;
  if(rem<(k[i]==1))return;
  row c={};
  for(int h=0;h<i;++h){
   int u=m[h]*k[i]*k[h]*m[i];
   for(int b=0;b<no;b++)u+=J[b].t*J[b].v[i]*J[b].v[h];
   if(u%(4*m[i]))return;
   c[h]=-u/(4*m[i])-RR[i][h];
   if(abs(c[h])>rem*2)return;
  }
  existing(i,no,rem,c,rem);return;
 }
 int t=J[j].t;
 int lo=-8;
 bool any=false;
 for(int h=0;h<i;h++)if(J[j].v[h])any=true;
 if(!any)lo=0;
 if(equals(j-1,j,i))lo=max(lo,J[j-1].v[i]);
 for(int b=lo;b<=8;b++){
  if((b-m[i])%2 || t*(b-m[i])%(2*m[i]))continue;
  if(t*b*b>m[i]*rem)continue;
  assert(t*b*b%m[i]==0);
  int used=t;
  for(int h=0;h<i;h++)used+=16*t*J[j].v[h]*J[j].v[h]/m[h];
  if(used+16*t*b*b/m[i]>256)continue;
  J[j].v[i]=b;
  chooseodd(i,j+1,rem-t*b*b/m[i]);
 }
 J[j].v[i]=0;
}
void fillrow(int i){

 if(i==n){complete();return;}
 int rem=16-m[i]*k[i]*k[i]-4*RR[i][i];
 if(rem<(k[i]==1)*4+(countfixed-1)*m[i])return;
 chooseodd(i,0,rem);
}
// Orbit sizes for the odd nonunits are powers of two totaling N-1.
void splitodd(int left,int t0){
 if(!left){
  int old=gf;
  if(gf==1 && countfixed>sumodd/2)gf=2;
  if(gf==2 && *max_element(k,k+n)==1 && 3*(Q-sumodd+1)<16*accumulate(m,m+n,0)) {gf=old;return;}
  fillrow(0);gf=old;return;
 }
 for(int t=t0;t<=left;t*=2){
  if(t*(1+16*count(m,m+n,1))>256)continue;
  J[no]=col{t};
  ++no;countfixed+=(t==1);
  splitodd(left-t,t);
  countfixed-=(t==1);--no;
 }
}
void run(){
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
  bool v=m[i]==m[j] && k[i]==k[j] && x[i]==x[j] && z[i]==z[j] && R[i][i]==R[j][j];
  for(int h=0;h<n;h++)if(h!=i && h!=j && R[i][h]!=R[j][h])v=false;
  twins[j][i]=v;
 }
 int maxo=12;
 Q=256-a*a;
 for(int i=0;i<n;i++){
  int b=a*k[i];
  Q-=16*m[i]*k[i]*k[i];
  for(int j=0;j<n;j++){
   b+=8*R[i][j]*k[j];
   int u=0;for(int t=0;t<n;t++)u+=R[i][t]*R[t][j];
   RR[i][j]=u;
  }
  G[i]=-m[i]*b;
  if(m[i]==1)maxo=min(maxo,16+1-k[i]*k[i]-4*(RR[i][i]+(k[i]==1)));
 }
 for(sumodd=4;sumodd<=maxo;sumodd+=4){
  no=ne=0;countfixed=1;
  splitodd(sumodd-1,1);
 }
}
int main(){
 ios::sync_with_stdio(false);
 cin.tie(nullptr);
 while(cin>>gf>>n>>p>>a){
  assert(n>0 && n<N);
  for(int i=0;i<n;++i){
   cin>>m[i]>>k[i]>>x[i]>>z[i];
   for(int j=0;j<n;++j)cin>>R[i][j];
  }
  assert(cin);
  ++systems[n];
  run();
 }
 cerr<<"orbits systems completions\n";
 for(int j=1;j<N;j++)if(systems[j])
  cerr<<j<<" "<<systems[j]<<" "<<output[j]<<"\n";
}
