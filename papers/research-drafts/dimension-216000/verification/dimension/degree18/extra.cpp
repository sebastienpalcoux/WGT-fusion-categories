#include <tuple>
// Complete further orbit rows after the test of the complementary column.
// Input: the stdout of fastdeg.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <vector>
using namespace std;
using ll=long long;
constexpr int N=68,P=10007;
using Row=array<int,N>;
int md(ll u){return (u%P+P)%P;}
int inv[P];
int n,no,nr,stop,amt,depth,serial;
Row d,c,t,h;int K[N][N];
long long hist[N],probes[N];
bool add(int i);
struct Search {
 int i,rank,scale;
 Row z,ord,left,wt,A[N],key[N],g[N+1],hi,lo;
 array<ll,N> cost[N+1]; int choice[N][268],number[N];
 bool forced[N];
 bool assign(int j,int u,int cost0,Row y){
  int r=ord[j];z[r]=u;
  for(int l=0;l<i+2;l++) y[l]-=u*A[j][l];
  return rem(j+1,cost0-u*u*wt[j],y);
 }
 bool rem(int j,int sum,Row y){
  if(sum<left[j])return false;
  if(j==amt){
   if(sum!=0)return false;
   for(int l=0;l<i+2;l++)if(y[l])return false;
   ++hist[i];
   if(i+1==min(amt,n+1+depth))return true;
   for(int l=i;l<amt;l++)K[i][l]=h[i]*z[l],K[l][i]=K[i][l]*t[i]/t[l];
   if(add(i+1))return true;
   return false;
  }
  for(int l=0;l<i+2;l++){
   if(ll(y[l])*y[l]*t[i]>ll(sum)*cost[j][l])return false;
   if(g[j][l] && y[l]%g[j][l])return false;
  }
  if(forced[j]){
   ll u0=0;
   for(int l=0;l<i+2;l++)u0+=ll(y[l])*key[j][l];
   int u=md(u0);if(u>P/2)u-=P;
   if(!allowed(ord[j],u) || ll(u)*u*wt[j]>sum)return false;
   return assign(j,u,sum,y);
  }
  for(int r=0;r<number[j];r++){
   int u=choice[j][r];
   if(u*u*wt[j]+left[j+1]>sum)break;
   if(assign(j,u,sum,y))return true;
  }
  return false;
 }
 bool allowed(int j,int u){
  if((u-t[j]*d[j])%2)return false;
  int v=h[i]*u*t[i];
  if(v%(t[j]*h[j]))return false;
  return (v/(t[j]*h[j])-t[i]*d[i])%2==0;
 }
 bool run(int idx){
  i=idx;
  ++probes[i];
  scale=*max_element(t.begin(),t.begin()+amt);
  int S=256/(h[i]*h[i])*scale;
  Row y={};y[i]=256*c[i]/h[i];y[i+1]=d[i]/h[i];
  for(int j=0;j<i;j++){
   assert(K[i][j]%h[i]==0);z[j]=K[i][j]/h[i];
   assert(allowed(j,z[j]));
   S-=z[j]*z[j]*t[i]*scale/t[j];
   for(int l=0;l<i;l++)y[l]-=z[j]*K[j][l];
   y[i]-=z[j]*d[j];y[i+1]-=z[j]*c[j];
  }
  if(S<0)return false;
  iota(ord.begin(),ord.end(),0);
  // Larger degrees first, for a stronger residual bound.
  stable_sort(ord.begin()+i,ord.begin()+amt,[&](int a,int b){
    return max(abs(d[a]),abs(c[a]))>max(abs(d[b]),abs(c[b]));
  });
  Row R[N]={};
  int e=i+2;
  for(int l=0;l<e;l++)R[l][l]=1;
  int piv=0;cost[amt]={};g[amt]={};left[amt]=0;
  for(int j=amt-1;j>=i;j--){
   int r=ord[j];
   for(int l=0;l<i;l++)A[j][l]=K[r][l];
   A[j][i]=d[r];A[j][i+1]=c[r];
   wt[j]=t[i]*scale/t[r];number[j]=0;
   for(int u=0;u*u*wt[j]<=S;u++)if(allowed(r,u)){
     choice[j][number[j]++]=u;
     if(u)choice[j][number[j]++]=-u;
   }
   if(!number[j])return false;
   left[j]=left[j+1]+choice[j][0]*choice[j][0]*wt[j];
   if(left[j]>S)return false;
   for(int l=0;l<e;l++){
    g[j][l]=gcd(g[j+1][l],A[j][l]);
    // Use a rounded-up overestimate of the squared norm if needed.
    cost[j][l]=cost[j+1][l]+(ll(A[j][l])*A[j][l]*t[r]+scale-1)/scale;
   }
   Row v={};int found=-1;
   for(int l=piv;l<e;l++){
    ll a=0;
    for(int k=0;k<e;k++)a+=ll(R[l][k])*A[j][k];
    v[l]=md(a);
    if(v[l])found=l;
   }
   forced[j]=(found!=-1);
   if(!forced[j])continue;
   swap(v[piv],v[found]);swap(R[piv],R[found]);
   for(int k=0;k<e;k++)key[j][k]=R[piv][k]=R[piv][k]*inv[v[piv]]%P;
   for(int l=piv+1;l<e;l++)if(v[l]){
    for(int k=0;k<e;k++)R[l][k]=md(R[l][k]-v[l]*R[piv][k]);
   }
   piv++;
  }
  for(int l=piv;l<e;l++){
   ll s=0;
   for(int k=0;k<e;k++)s+=ll(y[k])*R[l][k];
   if(s%P)return false;
  }
  return rem(i,S,y);
 }
};
bool add(int i){
 Search s;
 return s.run(i);
}
void relabel(){
 Row perm;iota(perm.begin(),perm.end(),0);
 stable_sort(perm.begin()+n+1,perm.begin()+amt,[](int a,int b){
  auto score=[](int j){return make_tuple(h[j],abs(K[j][0]),abs(d[j]));};
  return score(a)>score(b);
 });
 Row a=t,b=d,x=c,y=h;
 int F[N][N]={};
 for(int i=0;i<amt;i++){
  int u=perm[i];t[i]=a[u];d[i]=b[u];c[i]=x[u];h[i]=y[u];
  for(int j=0;j<amt;j++)F[i][j]=K[u][perm[j]];
 }
 for(int i=0;i<amt;i++)for(int j=0;j<amt;j++)K[i][j]=F[i][j];
}
int main(int argc,char**argv){
 inv[1]=1;
 for(int k=2;k<P;k++)inv[k]=P-(P/k)*inv[P%k]%P;
 for(int k=1;k<P;k++)assert(inv[k]*k%P==1);
 depth=argc<2?2:atoi(argv[1]);
 string s;int a;int pass=0;
 while(cin>>s){
  if(s=="orbits"){getline(cin,s);getline(cin,s);continue;}
  assert(s=="found");
  cin>>n>>a>>no>>nr;
  amt=n+1+nr;
  assert(amt+2<N);
  ostringstream txt;
  txt<<"found "<<n<<" "<<a<<" "<<no<<" "<<nr<<"\n";
  t[0]=d[0]=h[0]=1;K[0][0]=a;
  for(int i=1;i<amt;i++){
   int l;cin>>t[i]>>l>>d[i]>>c[i];
   txt<<t[i]<<" "<<l<<" "<<d[i]<<" "<<c[i];
   h[i]=abs(d[i])&-abs(d[i]);K[i][0]=(i<=n?4:1)*l;
   K[0][i]=t[i]*K[i][0];
   for(int j=1;j<=n;j++){
    int v;cin>>v;txt<<" "<<v;K[i][j]=(i<=n?8:4)*v;
    if(i>n)K[j][i]=t[i]*K[i][j]/t[j];
   }
   txt<<"\n";
  }
  assert(cin);
  ll u=0;for(int j=0;j<amt;j++)u+=K[0][j]*d[j];
  assert(u%256==0);c[0]=u/256;
  serial++;relabel();
  if(add(n+1)){
   ++pass;cout<<txt.str()<<flush;
  }
 }
 cerr<<serial<<" systems, "<<pass<<" passed at depth "<<depth<<"\n";
 return pass!=0;
}
