// Positive quotient at v2=8, support {2,3,7}, ternary heights at most three.
// Read stdout of seven/gram8.cpp, C++17. No bound on 7-heights.
// No heuristic or floating-point tests are used.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
using namespace std;
constexpr int N=17,R=11;
int K[N][N],t[N],h[N],d[N],n,m,r,Q;
int step_[N][N],base_[N][N];
long long total=0, feasible=0, steps=0, leaves=0, hits=0, gaps=0;
int max_e=0,systems=0,first=0,patterns=0;
int residue[N];
int zp(int u,int b){return (u%b+b)%b;}
bool valid(int i,int j,int v){
 if(v%h[i]||v*t[i]%t[j])return false;
 int z=v*t[i]/t[j];if(z%h[j])return false;
 if((v/h[i]-t[j]*h[j])%2||(z/h[j]-t[i]*h[i])%2)return false;
 return true;
}
void test();
// Complete K row by row. The previous rows determine orthogonality
// equations B. Eliminate by integer row operations, enumerate free
// columns by their weighted norm cost, then solve for pivot columns.
using i64=long long;
struct Equations{
 int i,free;
 int order[N],piv[N],rest[N],B[N][N+1];
 int lowest(int j){
  int z=base_[i][j]; z=min(z,step_[i][j]-z);
  return z*z*t[i]/t[j];
 }
 void gen(int u,int budget);
 void go(int i){
   this->i=i;
   if(i==n)return test();
   int bud=256;
   for(int l=0;l<i;l++)bud-=K[i][l]*K[l][i];
   if(bud<0)return;
   for(int l=0;l<i;l++){
    B[l][n]=0;
    for(int j=0;j<i;j++)B[l][n]-=K[i][j]*K[j][l];
    for(int j=i;j<n;j++)B[l][j]=K[j][l];
   }
   int ne=0; free=0;
   for(int col=n-1;col>=i;col--){
    int j=col, p=-1;
    for(int l=ne;l<i;l++)if(B[l][j]){p=l;break;}
    if(p<0){order[free++]=j;continue;}
    swap(B[ne],B[p]);
    for(int l=ne+1;l<i;l++){
     if(!B[l][j])continue;
     i64 f=B[ne][j],g=B[l][j],h=gcd(f,g);
     f/=h;g/=h;
     i64 v[N+1],k=0;
     for(int z=i;z<=n;z++){v[z]=f*B[l][z]-g*B[ne][z];k=gcd(k,v[z]);}
     for(int z=i;z<=n;z++){v[z]/=max<i64>(k,1);assert(abs(v[z])<=1000000000);B[l][z]=v[z];}
    }
    piv[ne++]=j;
   }
   for(int l=ne;l<i;l++)if(B[l][n])return;
   reverse(order,order+free);
   for(int l=0;l<ne;l++)order[free+l]=piv[ne-1-l];
   int f=n-i;rest[f]=0;
   for(int l=f-1;l>=0;l--)rest[l]=rest[l+1]+lowest(order[l]);
   if(bud>=rest[0])gen(0,bud);
 }
} eq[N];
void Equations::gen(int u,int budget){
 if(u==n-i){if(budget==0)eq[i+1].go(i+1);return;}
 int j=order[u];
 int unused=budget-rest[u+1];
 auto push=[&](int v){
  K[i][j]=v;K[j][i]=v*t[i]/t[j];
  gen(u+1,budget-v*K[j][i]);
 };
 if(u>=free){
  int row=n-i-u-1;
  long long A=B[row][n],D=B[row][j];
  for(int l=0;l<u;l++)A-=(i64)B[row][order[l]]*K[i][order[l]];
  if(A%D||abs(A/D)>64)return;
  int v=A/D;
  if(zp(v,step_[i][j])==base_[i][j]&&v*v*t[i]<=unused*t[j])push(v);
 }else{
  int ma=0;while((ma+1)*(ma+1)*t[i]<=unused*t[j])++ma;
  for(int v=-ma+zp(base_[i][j]+ma,step_[i][j]);v<=ma;v+=step_[i][j])push(v);
 }
}

using row=array<int,R+1>;
int U[R],Z[R],co[R]; // (d/h-1)/2 modulo 128, degree mod 27, signed coefficient
struct Pivot{int g;row b;};
Pivot cell[1<<R][R];
long long time_stamp[1<<R][R];
using System=array<row,N>;
System dyadic;
// Eliminate variable i from congruences modulo 256, keeping the
// solvability condition of the pivot by multiplying it by 256/g.
void eliminate(System &A,int i,Pivot*p){
 int g=256,b=-1;
 for(int l=0;l<n;l++)if(gcd(A[l][i],256)<g){g=gcd(A[l][i],256);b=l;}
 if(g==256){if(p)*p=Pivot{256,{}};return;}
 int u=1;while((A[b][i]/g*u)% (256/g)!=1)u+=2;
 row B=A[b];for(int z=0;z<=r;z++)B[z]=B[z]*u%256;
 assert(B[i]==g);if(p){p->g=g;p->b=B;}
 for(int l=0;l<n;l++){
  int f=A[l][i]/g;
  for(int z=0;z<=r;z++)A[l][z]=zp(A[l][z]-f*B[z],256);
 }
 for(int z=0;z<=r;z++)A[b][z]=B[z]*(256/g)%256;
}
const Pivot& pivot(int mask,int i){
 auto &p=cell[mask][i];
 if(time_stamp[mask][i]!=total){
  auto B=dyadic;
  for(int l=0;l<r;l++)if(l!=i&&(mask>>l&1))eliminate(B,l,nullptr);
  eliminate(B,i,&p); time_stamp[mask][i]=total;
 }
 return p;
}
// At a complete assignment only ternary divisibility remains.
void leaf(){
 ++leaves;
 for(int l=1;l<n;l++){
  int mod=l<m?abs(d[l])/4:abs(co[l-m])/h[l],u=0;
  if(mod<=1)continue;
  for(int z=0;z<m;z++)u+=K[l][z]*d[z];
  for(int z=0;z<r;z++)u+=K[l][m+z]*Z[z];
  if(u%mod)return;
 }
 ++hits;
}
// Assign the labels with exponent e in increasing index order.
// For a remaining label q, carry[q] is its Kd partial sum divided by
// 7^e. The argument p is 7^e modulo 256*27.
void search(int mask,int start,int e,int p,const row&carry){
 ++steps;max_e=max(max_e,e);
 if(mask==0)return leaf();
 bool zero=true,can_raise=true;row next={};
 for(int l=0;l<r;l++)if(mask>>l&1){
  if(carry[l])zero=false;
  if(carry[l]%7)can_raise=false;
  next[l]=carry[l]/7;
 }
 if(zero&&start==0){++gaps;return;} // unresolved, counted as a failure
 if(can_raise)search(mask,0,e+1,7*p%6912,next);
 for(int i=start;i<r;i++)if(mask>>i&1){
  auto &w=pivot(mask,i);
  int u=w.b[r];
  for(int k=0;k<r;k++)if(!(mask>>k&1))u+=w.b[k]*U[k];
  for(int a:{1,3,9,27}){
   if(a==1&&h[m+i]==1)continue;
   for(int s:{-1,1}){
    if((s*a*h[m+i]-residue[m+i])%3)continue;
    int b=p*s*a;
    int val=zp(b,256)/2;
    if((u+w.g*val)%256)continue;
    U[i]=val;co[i]=s*a*h[m+i];Z[i]=b*h[m+i]%27;
    int sub=mask^(1<<i);
    row cc={};
    for(int q=0;q<r;q++)if(sub>>q&1)
      cc[q]=carry[q]+co[i]*K[m+q][m+i];
    search(sub,i+1,e,p,cc);
   }
  }
 }
}
bool solve2(int nr){
 for(int l=0;l<nr;l++){
  int b=0; for(int i=0;i<m;i++)b+=K[l][i]*d[i];
  for(int i=0;i<r;i++){
   int a=K[l][m+i]*h[m+i];b+=a;
   dyadic[l][i]=zp(2*a,256);
  }
  dyadic[l][r]=zp(b,256);
 }
 for(int l=nr;l<n;l++)dyadic[l]={};
 auto B=dyadic;
 for(int i=0;i<r;i++)eliminate(B,i,nullptr);
 for(int l=0;l<nr;l++)if(B[l][r])return false;
 return true;
}
void test(){
 ++total;
 // Recheck all equations after completion.
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  int z=0;for(int l=0;l<n;l++)z+=K[i][l]*K[l][j];
  assert(z==256*(i==j));
  assert(K[i][j]*t[i]==K[j][i]*t[j]&&valid(i,j,K[i][j]));
 }
 if(!solve2(n))return;
 ++feasible;
 row carry={};
 for(int i=0;i<r;i++){
  for(int l=0;l<m;l++)carry[i]+=K[m+i][l]*d[l];
  assert(carry[i]%7==0);carry[i]/=7;
 }
 // Before the 7-adic search, choose the degree residues at three.
 int b=1;
 for(int i=m;i<n;i++)if(h[i]>1)b*=3;
 for(int w=0;w<b;w++){
  int q=w;
  for(int i=0;i<m;i++)residue[i]=d[i]%3;
  for(int i=m;i<n;i++){
   residue[i]=0;
   if(h[i]>1){residue[i]=q%3;q/=3;}
  }
  bool ok=true;
  for(int i=1;i<n&&ok;i++)if(residue[i]==0){
   int u=0;
   for(int z=0;z<n;z++)u+=K[i][z]*residue[z];
   ok=u%3==0;
  }
  if(ok){++patterns;search(Q-1,0,1,7,carry);}
 }
}
// Residual degrees must all be divisible by seven: solve Kc=d
// modulo seven using c=0 wherever the residual degree is a multiple
// of seven. The only possible exceptions are non-marked 36,108.
// The proof below uses the neutral support of c: non-marked 36,108
// are active, so c is zero at these exceptions as well.
bool seventh(){
 int count=0;
 {
  int z=1;
  for(int i=0;i<m;i++)z*=7;
  for(int a=0;a<z;a++){
   int c[N],b=a;for(int i=0;i<m;i++){c[i]=b%7;b/=7;}
   bool ok=true,extra=false;
   for(int i=0;i<n&&ok;i++){
    int w=0;
    for(int l=0;l<m;l++)w+=K[i][l]*c[l];
    int v=zp(w,7);
    if(i<m)ok=v==zp(d[i],7);
    else if(v){
     ok=h[i]==4&&v!=2&&v!=5;
     extra=true;
    }
   }
   if(ok){assert(!extra);++count;}
  }
 }
 return count>0;
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int a,p,odd,even,k;
 while(cin>>k>>p>>a>>odd>>even){
  ++systems;
  m=k+1;r=odd+even;n=m+r;assert(n+1<N&&r<R&&m<=5);Q=1<<r;
  K[0][0]=a;h[0]=t[0]=d[0]=1;
  for(int i=1;i<m;i++){
   int b,x,z;cin>>t[i]>>b>>x>>z;h[i]=4;
   d[i]=abs(x)==1?-108*x:18*x;
   K[i][0]=4*b;K[0][i]=t[i]*K[i][0];
   for(int l=1;l<m;l++){int u;cin>>u;K[i][l]=8*u;}
  }
  for(int i=m;i<n;i++){
   cin>>t[i]>>K[i][0];
   int v=abs(K[i][0]);h[i]=v&-v;d[i]=0;
   for(int j=1;j<m;j++){int u;cin>>u;K[i][j]=4*u;}
   for(int j=0;j<m;j++){
    assert(K[i][j]*t[i]%t[j]==0);
    K[j][i]=K[i][j]*t[i]/t[j];
   }
  }
  assert(cin);
  for(int i=0;i<n;i++)assert(t[i]>0&&t[i]<=4&&h[i]>0&&h[i]<=4);
  assert(seventh());
  if(!solve2(m))continue;
  ++first;
  // Larger dyadic parts first. This is only a change of order.
  for(int i=m;i<n;i++)for(int j=i+1;j<n;j++)if(h[i]<h[j]){
   swap(t[i],t[j]);swap(h[i],h[j]);swap(K[i],K[j]);
   for(int l=0;l<n;l++)swap(K[l][i],K[l][j]);
  }
  for(int i=m;i<n;i++)for(int j=i;j<n;j++){
   int a=0;while(!valid(i,j,a)){a++;assert(a<64);}
   int b=a+1;while(!valid(i,j,b)){b++;assert(b<128);}
   base_[i][j]=a;step_[i][j]=b-a;
  }
  eq[m].go(m);

 }
 assert(cin.eof()&&systems==132);
 cout<<"Gram systems "<<systems<<" first check "<<first<<" complete K "<<total<<" dyadically feasible "<<feasible<<" ternary patterns "<<patterns<<"\n";
 cout<<"nodes "<<steps<<" largest level "<<max_e<<" leaves "<<leaves<<" gaps "<<gaps<<" hits "<<hits<<"\n";
 assert(gaps==0&&hits==0);
}

