// Compile with g++ -std=c++17 -O3 dyadic6.cpp -o dyadic6
// Usage: ./dyadic6 4 3   (number of odd and even labels).
// Write one integer record per surviving high submatrix to stdout.
// The companion Python script cycles through all admissible parameters.
// We work on orbit indicators. The symbol a counts the A-orbits.
// Vertices correspond to H-orbits. The weights are wt, residues x,
// weighted symmetric matrix M. used[i] is the partial value (M^2)_ii.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
const int N=16;
using Arr=array<int,N>;
struct Node{
 int m;
 Arr x;
 int cost;
};
Arr wt,x,used,hi;
array<Arr,N>M;
int a,n;


vector<Node> verts;


// Test the PSD condition on the first t fully known rows of M,
// counting the first k columns only (dropping columns relaxes PSD).
// Fraction-free symmetric elimination, with exact division checked.
bool semipos(int t, int k){
 long long A[16][16];
 for(int i=0;i<t;i++)for(int j=0;j<t;j++){
   long long v=-wt[i]*wt[j];
   if(i==j)v+=16*wt[i];
   for(int h=0;h<k;h++)v-=4*wt[i]*M[i][h]*M[h][j];
   A[i][j]=v;
 }
 long long d=1;
 for(int i=0;i<t;i++){
  long long e=A[i][i];
  if(e<0)return false;
  if(!e){for(int j=i+1;j<t;j++)if(A[i][j])return false;continue;}
  for(int j=i+1;j<t;j++)for(int h=i+1;h<t;h++){
    __int128 v=(__int128)A[j][h]*e-(__int128)A[j][i]*A[i][h];
    A[j][h]=v/d;
    assert(v==(__int128)A[j][h]*d);
  }
  d=e;
 }
 return true;
}
void report(int t){
 
 if(!semipos(t,t))return;
 cout<<n<<" "<<a<<" "<<t;
 for(int i=0;i<t;i++)cout<<" "<<wt[i];
 for(int i=0;i<t;i++)cout<<" "<<x[i];
 for(int i=0;i<t;i++)for(int j=i;j<t;j++)cout<<" "<<M[i][j];
 cout<<"\n";
}
// Complete the submatrix on the B and C vertices.
void edgesB(int i,int j,int t){
 if(i==t){report(t);return;}
 if(j==t){
  if(i>=a && wt[i]==1 && used[i]!=(n==8?2:3))return;
  if(!semipos(i+1,t))return;
  if(x[i]==0){
   int c=1;for(int k=a;k<t;k++)c+=M[i][k]*x[k];
   if(c%3)return;
  }
  edgesB(i+1,i+1,t);return;
 }
 edgesB(i,j+1,t);
 int u=max(1,wt[j]/wt[i]),v=max(1,wt[i]/wt[j]);int c=u*v;
 if(used[i]+c>hi[i]||used[j]+c>hi[j])return;
 used[i]+=c;if(i!=j)used[j]+=c;
 for(int s:{-1,1}){
  M[i][j]=s*u;M[j][i]=s*v;edgesB(i,j+1,t);
 }
 M[i][j]=M[j][i]=0;
 used[i]-=c;if(i!=j)used[j]-=c;
}
// Assign x modulo 3 to non-A vertices.
void colors(int l,int t){
 if(l==t){
  
  for(int i=0;i<a;i++){
   int s=1;for(int j=a;j<t;j++)s+=M[i][j]*x[j];
   if(s%3)return;
  }
  
  edgesB(a,a,t);return;
 }
 bool identical=l>a&&wt[l-1]==wt[l];for(int i=0;i<a;i++)if(M[l-1][i]!=M[l][i])identical=false;
 for(int y:{-1,0,1}){
  if(y==0&&used[l]==hi[l])continue;
  if(identical&&y<x[l-1])continue;
  x[l]=y;colors(l+1,t);
 }
}
// Append non-A vertices, lexicographically by their index in verts.
// Every non-A vertex must meet A, and conversely. One H-row has
// capacity at most three. A needs weight at least two.
void attach(int idx,int t,int remain){
 if(!remain){
  for(int i=0;i<a;i++){
   int c=0;for(int j=a;j<t;j++) c+=M[i][j]!=0;
   if(!c)return;
  }
  if(!semipos(a,t))return;colors(a,t);return;
 }
 int z=0,cap=0;
 for(int i=0;i<a;i++){
   int c=0;for(int j=a;j<t;j++)c+=M[i][j]!=0;
   if(!c&&used[i]>=hi[i])return;
   if(!c)z++;
   cap+=(hi[i]-used[i])*wt[i];
 }
 if(z*2>3*remain||cap<remain)return;
 for(int j=idx;j<verts.size();j++){
  auto &v=verts[j];if(v.m>remain)continue;
  bool ok=true;
  for(int i=0;i<a;i++)if(used[i]+v.x[i]*v.x[i]*v.m/wt[i]>hi[i])ok=false;
  if(!ok)continue;
  wt[t]=v.m;used[t]=v.cost;hi[t]=v.m==4||(n==8&&v.m==1)?2:3;
  for(int i=0;i<a;i++){
   M[t][i]=v.x[i];M[i][t]=v.x[i]*v.m/wt[i];used[i]+=M[t][i]*M[i][t];
  }
  attach(j,t+1,remain-v.m);
  for(int i=0;i<a;i++){used[i]-=M[t][i]*M[i][t];M[t][i]=M[i][t]=0;}
  used[t]=0;
 }
}
// Enumerate rows from a non-A vertex to the A-vertices.
void makeverts(int i,int m,int cost,int sum,Arr& v){
 if(i==a){
  if((sum-1)%5==0)verts.push_back({m,v,cost});
  return;
 }
 v[i]=0;makeverts(i+1,m,cost,sum,v);
 int l=max(1,wt[i]/m),u=max(1,m/wt[i]),c=l*u;
 if(cost+c>((m==4||(n==8&&m==1))?2:3) || used[i]+c>hi[i])return;
 for(int s:{-1,1}){
  v[i]=l*s;makeverts(i+1,m,cost+c,sum+v[i]*x[i],v);
 }
 v[i]=0;
}
// Fill the A-A part. Reserve capacity at every A for a B partner.
void edgesA(int i,int j,int h){
 if(i==a){
  
  if(!semipos(a,a))return;Arr v{};verts.clear();
  for(int m:{1,2,4})makeverts(0,m,0,0,v);
  attach(0,a,h);return;
 }
 if(j==a){edgesA(i+1,i+1,h);return;}
 edgesA(i,j+1,h);
 int u=max(1,wt[j]/wt[i]),v=max(1,wt[i]/wt[j]);int c=u*v;
 if(used[i]+c>=hi[i]||used[j]+c>=hi[j])return;
 used[i]+=c;if(i!=j)used[j]+=c;
 for(int s:{-1,1}){
   M[i][j]=s*u;M[j][i]=s*v;edgesA(i,j+1,h);
 }
 M[i][j]=M[j][i]=0;
 used[i]-=c;if(i!=j)used[j]-=c;
}
// A weights 2,4 with all four nonzero residues modulo 5.
void chooseA(int h,int rem,int s,int i){
 if(i && rem>0 && rem*3>=h-rem&&3*(h-rem)>=rem){
  a=i;edgesA(0,0,rem);
 }
 if(rem<3)return;
 for(int k=s;k<8;k++){
  wt[i]=k<4?2:4;
  x[i]=1+(k%4);
  hi[i]=wt[i]==4?2:3;
  chooseA(h,rem-wt[i],k,i+1);
 }
}
int main(int argc,char**argv){
 if(argc!=3)return 2;
 n=atoi(argv[1]);
 int numH=atoi(argv[2]);
 assert((n==4||n==8) && numH>=3 && numH<=15);
 chooseA(numH,numH,0,0);
}
