// Positive quotient at v2=8, support {2,3,5}, ternary heights at most three.
// Read stdout of degree18/gram8.cpp, C++17. No bound on 5-heights.
// Tests all 17,673 systems, including 2875, 2971 and 2972.
// Use --only ID for one profile, --detail for per-ID counts.
// No visit caps, heuristic or floating-point tests are used.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <algorithm>
#include <array>
#include <climits>
#include <string>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
using namespace std;
static_assert(CHAR_BIT==8 && sizeof(int)>=4 && sizeof(long long)>=8);
constexpr int N=32,R=19;
int K[N][N],t[N],h[N],d[N],n,m,r,Q;
int step_[N][N],base_[N][N];
using i64=long long;
i64 total=0, feasible=0, steps=0, leaves=0, hits=0, gaps=0, patterns=0;
i64 ck=0, stopped=0;
int max_e=0,systems=0,first=0,checks=0,marked=0;
int residue[N],lmin[N];
bool solve2(int);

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
bool special=false;
#include <vector>

using vectorN=array<int,N>;
struct pair3 { vectorN x,y; };
vector<pair3> pairs;
vector<int> rows[N];
int dotmod(int i,const vectorN& a,int p){
 int z=K[i][0]*a[0];
 for(int j=m;j<n&&h[j]>1;j++)z+=K[i][j]*a[j];
 return zp(z,p);
}
void pairinit(){
 pairs.clear();
 vectorN x={},y={};
 x[0]=1;
 int u=m;
 while(u<n&&h[u]>1)++u;
 assert(n-u==7);
 for(int i=u;i<n;i++)assert(h[i]==1);
 auto generate_y=[&](auto &self,int i)->void{
    if(i==u) {
       for(int l=0;l<m;l++)if(dotmod(l,y,3)!=x[l])return;
       pairs.push_back(pair3{x,y});
       return;
    }
    for(int a=0;a<(x[i]?3:1);a++){y[i]=a;self(self,i+1);}
 };
 auto generate_x=[&](auto &self,int i)->void{
    if(i==u) {
       for(int l=1;l<m;l++)if(dotmod(l,x,3))return;
       y[0]=dotmod(0,x,3);
       generate_y(generate_y,m);return;
    }
    for(int a=0;a<3;a++){x[i]=a;self(self,i+1);}
 };
 generate_x(generate_x,m);
 rows[m].clear();
 for(int i=0;i<int(pairs.size());i++)rows[m].push_back(i);
}
bool next3(int i) {
 auto& v=rows[i];v.clear();
 int row=i-1;
 for(int j:rows[row]){
    auto&p=pairs[j];
    if(dotmod(row,p.x,3)==p.y[row]&&dotmod(row,p.y,3)==p.x[row])v.push_back(j);
 }
 return !v.empty();
}

vector<vectorN> actions;
vector<int> stab[N];
void syminit(){
 vectorN g={},used={};
 actions.clear();
 iota(g.begin(),g.end(),0);
 do{
    auto lift=[&](auto&self,int b)->void{
      if(b==n){
         for(int i=0;i<n;i++){
            assert(d[g[i]]==d[i]&&t[g[i]]==t[i]&&h[g[i]]==h[i]);
            for(int j=0;j<m;j++)assert(K[g[i]][g[j]]==K[i][j]);
         }
         actions.push_back(g);return;
      }
      for(int j=m;j<n;j++)if(!used[j]&&h[j]==h[b]&&t[j]==t[b]){
         bool ok=true;for(int k=0;k<m;k++)if(K[b][k]!=K[j][g[k]])ok=false;
         if(ok){g[b]=j;used[j]=1;self(self,b+1);used[j]=0;}
      }
    };
    bool ok=true;
    for(int j=0;j<m;j++){
       if(t[j]!=t[g[j]]||d[j]!=d[g[j]])ok=false;
       for(int k=0;k<m;k++)if(K[j][k]!=K[g[j]][g[k]])ok=false;
    }
    if(ok)lift(lift,m);
 }while(next_permutation(g.begin()+1,g.begin()+m));
 for(int j=0;j<int(actions.size());j++)for(int b=m;b<n;b++)assert(lmin[b]==lmin[actions[j][b]]);
 stab[m].clear();for(int j=1;j<int(actions.size());j++)stab[m].push_back(j);
}
bool canon(int i){
 int row=i-1;
 auto& st=stab[i];st.clear();
 for(int id:stab[row]){
    auto& g=actions[id];
    if(g[row]!=row)continue;
    bool eq=true;
    for(int j=row;j<n;j++)if(K[row][j]!=K[row][g[j]]){
        if(K[row][j]>K[row][g[j]])return false;
        eq=false;break;
    }
    if(eq)st.push_back(id);
 }
 return true;
}

struct Equations{
 int i,free;
 int cond[N][N+1],same[N][N],pos[N],mind;
 bool modular(){
   using Qrow=array<unsigned char,N+1>;
   Qrow A[N]={};int q=n-i;
   for(int l=0;l<i;l++){
     int b=0;
     for(int j=0;j<i;j++)b+=K[i][j]*K[j][l];
     for(int u=0;u<q;u++){
       int j=order[u];b+=base_[i][j]*K[j][l];
       A[l][u]=step_[i][j]*K[j][l];
     }
     A[l][q]=b;
   }
   for(int u=q-1;u>=0;u--){
     int c=256,l=-1;
     for(int j=0;j<i;j++)if(A[j][u]){
       int z=(A[j][u]&-A[j][u]);
       if(z<c){l=j;c=z;if(c==1)break;}
     }
     if(l<0){cond[u][u]=0;continue;}
     int v=1;while(v*A[l][u]%256!=c)v+=2;
     Qrow r=A[l];for(int j=0;j<=q;j++)r[j]*=v;
     for(int j=0;j<i;j++)if(A[j][u]){
       int a=A[j][u]/c;
       for(int k=0;k<=N;k++)A[j][k]-=a*r[k];
     }
     for(int j=0;j<=q;j++){A[l][j]=r[j]*(256/c);cond[u][j]=r[j];}
   }
   for(int j=0;j<i;j++)if(A[j][q])return false;
   return true;
 }
 int order[N],piv[N],rest[N],B[N][N+1];
 int lowest(int j){
  int z=base_[i][j]; z=min(z,step_[i][j]-z);
  return z*z*t[i]/t[j];
 }
 void gen(int u,int budget);
 void go(int i){
   this->i=i;
   if(special&&i>m&&(!canon(i)||!next3(i)))return;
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
   if(bud<rest[0])return;
   if(free>=2&&!modular())return;
   for(int u=0;u<f;u++)pos[order[u]]=u;
   mind=-64;
   for(int j=m;j<i;j++)if(t[i]==t[j]&&h[i]==h[j]){
     int l=0;while(l<j&&K[l][i]==K[l][j])l++;
     if(l==j)mind=max(mind,K[j][j]);
   }
   for(int j=i+1;j<n;j++)for(int k=i+1;k<n;k++){
     bool v=t[j]==t[k]&&h[j]==h[k];
     for(int l=0;l<i&&v;l++)v=K[l][j]==K[l][k];
     same[j][k]=v;
   }
   gen(0,bud);
 }
} eq[N];
void Equations::gen(int u,int budget){
 ++ck;
 if(u==n-i){if(budget==0)eq[i+1].go(i+1);return;}
 int j=order[u];
 int unused=budget-rest[u+1];
 int lo=j==i?mind:-64,hi=64;
 if(j>i)for(int k=i+1;k<n;k++)if(pos[k]<u&&same[j][k]){
    if(k<j)lo=max(lo,K[i][k]);else hi=min(hi,K[i][k]);
 }
 if(lo>hi)return;
 int b=0;bool apply=free>=2&&u<free&&cond[u][u]!=0;
 if(apply){
   b=cond[u][n-i];
   for(int k=0;k<u;k++){int z=order[k];b+=cond[u][k]*((K[i][z]-base_[i][z])/step_[i][z]);}
 }
 auto push=[&](int v){
  if(v<lo||v>hi)return;
  if(apply&&(b+cond[u][u]*((v-base_[i][j])/step_[i][j]))%256)return;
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
int U[R],Z[R],co[R]; // (d/h-1)/2 modulo 128, degree mod 6912, signed coefficient
using Urow=array<unsigned char,R+1>;
struct Pivot{int g;Urow b;};
struct Slot { Pivot p; long long stamp; int mask,i; };
Slot cache[65536];
using System=array<Urow,N>;
System dyadic;
// Eliminate variable i from congruences modulo 256, keeping the
// solvability condition of the pivot by multiplying it by 256/g.
void eliminate(System &A,int i,Pivot*p){
 int g=256,b=-1;
 for(int l=0;l<n;l++)if(gcd(A[l][i],256)<g){g=gcd(A[l][i],256);b=l;}
 if(g==256){if(p)*p=Pivot{256,{}};return;}
 int u=1;while((A[b][i]/g*u)% (256/g)!=1)u+=2;
 Urow B=A[b];for(int z=0;z<=r;z++)B[z]=B[z]*u%256;
 assert(B[i]==g);if(p){p->g=g;p->b=B;}
 for(int l=0;l<n;l++){
  int f=A[l][i]/g;
  if(f)for(int z=0;z<=R;z++)A[l][z]-=f*B[z];
 }
 for(int z=0;z<=r;z++)A[b][z]=B[z]*(256/g)%256;
}
// Return a copy. A recursive call may evict this entry before the caller
// has tried all of its candidate coefficients.
Pivot pivot(int mask,int i){
 auto& slot=cache[((mask*78126861u)^i)%65536];
 auto& p=slot.p;
 if(slot.stamp!=total||slot.i!=i||slot.mask!=mask){
  auto B=dyadic;
  for(int l=0;l<r;l++)if(l!=i&&(mask>>l&1))eliminate(B,l,nullptr);
  eliminate(B,i,&p); slot.stamp=total;slot.i=i;slot.mask=mask;
 }
 return p;
}
// At a complete assignment only ternary divisibility remains.
void leaf(){
 ++leaves;
 bool good=true;
 for(int l=0;l<n;l++){
  int mod=l<m?abs(d[l])/h[l]:abs(co[l-m])/h[l],u=0;
  for(int z=0;z<m;z++)u+=K[l][z]*d[z];
  for(int z=0;z<r;z++)u+=K[l][m+z]*Z[z];
  assert(u%256==0);
  if(u%mod)good=false;
 }
 if(good){
    ++hits;
    cerr<<"Surviving profile "<<systems<<" at leaf "<<leaves<<endl;
 }
}
// Assign the labels with exponent e in increasing index order.
// For a remaining label q, carry[q] is its Kd partial sum divided by
// 5^e. The argument p is 5^e modulo 256*27.
int pr5[R][R+1],np[R];
void search(int mask,int start,int e,int p,const row&carry,bool force=false){
 ++steps;max_e=max(max_e,e);
 if(mask==0)return leaf();
 bool zero=true,can_raise=true;row next={};
 for(int l=0;l<r;l++)if(mask>>l&1){
  if(carry[l])zero=false;
  if(carry[l]%5)can_raise=false;
  next[l]=carry[l]/5;
 }
 // At an all-zero start every remaining term can be shifted by a
 // full period. The first nonempty level must still respect lmin.
 if(zero&&start==0&&!force){
    ++gaps;
    int q=p;
    for(int jump=0;jump<576+(e==1);jump++){
       search(mask,0,e+jump,q,carry,true);
       q=5*q%6912;
    }
    return;
 }
 if(can_raise&&!force)search(mask,0,e+1,5*p%6912,next);
 for(int i=start;i<r;i++)if(mask>>i&1){
  if(e==1&&residue[m+i]&&lmin[m+i]>1)continue;
  int target=0;
  if(e==1&&np[i]){
    target=pr5[i][r];
    for(int k=0;k<i;k++)if(!(mask>>k&1))target+=pr5[i][k]*co[k];
    target=zp(target,5);
    if(target==0)continue;
  }
  const auto w=pivot(mask,i);
  int u=w.b[r];
  for(int k=0;k<r;k++)if(!(mask>>k&1))u+=w.b[k]*U[k];
  for(int a:{1,3,9,27}){
   if(a==1&&e<lmin[m+i])continue;
   for(int s:{-1,1}){
    if((p*s*a*h[m+i]-residue[m+i])%3)continue;
    if(target&&(target+np[i]*s*a*h[m+i])%5)continue;
    int b=p*s*a;
    int val=zp(b,256)/2;
    if((u+w.g*val)%256)continue;
    U[i]=val;co[i]=s*a*h[m+i];Z[i]=b*h[m+i]%6912;
    int sub=mask^(1<<i);
    row cc={};
    for(int q=0;q<r;q++)if(sub>>q&1)
      cc[q]=carry[q]+co[i]*K[m+q][m+i];
    search(sub,i+1,e,p,cc);
   }
  }
  if(target!=0)break;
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
  assert(carry[i]%5==0);carry[i]/=5;
 }
 // Only even residual orbits can be three-free.
 int u=m;
 while(u<n&&h[u]>1)u++;
 for(int i=u;i<n;i++)assert(h[i]==1);
 int e=u-m;
 int B[N][R+1]={},pivot[R]={},freecols[R]={};
 for(int i=1;i<n;i++)if(i<m||i>=u){
  B[i][e]=zp(K[i][0],3);
  for(int j=0;j<e;j++)B[i][j]=zp(K[i][j+m],3);
 }
 int rank=0,nf=0;
 for(int j=0;j<e;j++){
  int l=rank;while(l<n&&B[l][j]==0)l++;
  if(l==n){freecols[nf++]=j;continue;}
  swap(B[l],B[rank]);int z=B[rank][j];
  for(int k=j;k<=e;k++)B[rank][k]=B[rank][k]*z%3;
  for(int i=0;i<n;i++)if(i!=rank&&B[i][j]){
   int f=B[i][j];
   for(int k=j;k<=e;k++)B[i][k]=zp(B[i][k]-f*B[rank][k],3);
  }
  pivot[rank++]=j;
 }
 for(int i=rank;i<n;i++)if(B[i][e])return;
 int b=1;for(int j=0;j<nf;j++)b*=3;
 for(int i=0;i<m;i++)residue[i]=d[i]%3;
 for(int i=m;i<n;i++)residue[i]=0;
 for(int w=0;w<b;w++){
  int q=w;
  for(int j=0;j<nf;j++)residue[m+freecols[j]]=q%3,q/=3;
  for(int j=0;j<rank;j++){
   int f=B[j][e];
   for(int k=0;k<nf;k++)f+=B[j][freecols[k]]*residue[m+freecols[k]];
   residue[m+pivot[j]]=zp(-f,3);
  }
  bool ok=true;
  for(int i=m;i<u&&ok;i++)if(!residue[i]){
   int f=K[i][0];
   for(int l=m;l<u;l++)f+=K[i][l]*residue[l];
   ok=f%3==0;
  }
  if(!ok)continue;
  if(special){
   bool covered=false;
   for(auto j:rows[n]){
    bool matches=true;for(int u=0;u<n;u++)matches &= (residue[u]==pairs[j].x[u]);
    if(matches)covered=true;
   }
   assert(covered);
  }
  ++patterns;
  // At forced high 5-powers, linear system on exponent-one coefficients.
  int A[R][R+1]={},nr=0;
  for(int i=0;i<e;i++)if(residue[m+i]&&lmin[m+i]>1){
   A[nr][r]=zp(carry[i],5);
   for(int j=0;j<r;j++)if(!residue[m+j]||lmin[m+j]==1)A[nr][j]=zp(K[m+i][m+j],5);
   ++nr;
  }
  int rk=0;
  for(int j=r-1;j>=0;j--){
   np[j]=0;
   int l=rk;while(l<nr&&A[l][j]==0)l++;
   if(l==nr)continue;
   swap(A[l],A[rk]);int z=A[rk][j];
   for(int i=rk+1;i<nr;i++)if(A[i][j]){
    int f=A[i][j];
    for(int k=0;k<=r;k++)A[i][k]=zp(z*A[i][k]-f*A[rk][k],5);
   }
   np[j]=z;for(int k=0;k<=r;k++)pr5[j][k]=A[rk][k];
   ++rk;
  }
  for(int i=rk;i<nr;i++)if(A[i][r])ok=false;
  if(ok)search(Q-1,0,1,5,carry);
 }
}
int main(int argc,char**argv){
 int only=0;bool detail=false,all=false;
 for(int j=1;j<argc;j++){
   string arg=argv[j];
   if(arg=="--detail")detail=true;
   else if(arg=="--all")all=true;
   else if(arg=="--only"&&j+1<argc){
     only=stoi(argv[++j]);assert(1<=only&&only<=17673);
   }else return 2;
 }
 assert(!all||only==0);
 int power=1;
 for(int k=0;k<576;k++)power=power*5%6912;
 assert(power==1);
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int a,p,odd,even,k;
 while(cin>>k>>p>>a>>odd>>even){
  ++systems;
  assert(k>0&&k<=11&&odd>=0&&even>=0&&odd+even<R);
  m=k+1;r=odd+even;n=m+r;assert(n+1<N&&r<R&&m<=12);Q=1<<r;
  bool ng=false;K[0][0]=a;h[0]=t[0]=d[0]=1;
  for(int i=1;i<m;i++){
   int b,x,z;cin>>t[i]>>b>>x>>z;h[i]=4;
   assert(abs(x)==1||abs(x)==2);
   d[i]=abs(x)==1?-36*x:54*x;ng|=(z-p*x)%5!=0;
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
  for(int i=0;i<n;i++)assert(t[i]>0&&t[i]<=16&&h[i]>0&&h[i]<=4);
  special=systems==2875||systems==2971||systems==2972;
  if(only&&systems!=only){++stopped;continue;}
  ++checks;
  if(ng)continue;
  ++marked;assert(abs(p)==1);
  for(int i=0;i<m;i++)for(int j=0;j<n;j++){
    assert(valid(i,j,K[i][j])&&K[i][j]*t[i]==K[j][i]*t[j]);
    if(j<m){
      int z=0;for(int l=0;l<n;l++)z+=K[i][l]*K[l][j];
      assert(z==256*(i==j));
    }
  }
  i64 t0=total,f0=feasible,s0=steps,g0=gaps,hit0=hits,pat0=patterns,l0=leaves,c0=ck;
  if(!solve2(m))continue;
  ++first;
  // Larger dyadic parts first. This is only a change of order.
  for(int i=m;i<n;i++)for(int j=i+1;j<n;j++)if(h[i]<h[j]||(special&&h[i]==h[j]&&abs(K[i][0])<abs(K[j][0]))){
   swap(t[i],t[j]);swap(h[i],h[j]);swap(K[i],K[j]);
   for(int l=0;l<n;l++)swap(K[l][i],K[l][j]);
  }
  for(int i=m;i<n;i++){
   // Singleton degree 10 or 20 requires at least 5 translates.
   lmin[i]=1;
   if(t[i]==1&&h[i]>1){
     int cnt=0;
     for(int z=m;z<n;z++)if(t[z]==1&&abs(K[z][0])==abs(K[i][0]))++cnt;
     if(cnt<5)lmin[i]=2;
     for(int z=1;z<m;z++)if(K[i][z]){
       cnt=0;
       for(int w=1;w<m;w++)if(t[z]==t[w]&&d[z]==d[w]&&K[z][0]==K[w][0])++cnt;
       if(cnt<5)lmin[i]=2;
     }
   }
  }
  for(int i=m;i<n;i++)for(int j=i;j<n;j++){
   int a=0;while(!valid(i,j,a)){a++;assert(a<64);}
   int b=a+1;while(!valid(i,j,b)){b++;assert(b<128);}
   base_[i][j]=a;step_[i][j]=b-a;
  }
  if(special){
    syminit();pairinit();
    cout<<"ID "<<systems<<" symmetries "<<actions.size()<<" ternary pairs "<<pairs.size()<<endl;
  }
  eq[m].go(m);
  if(detail||special||systems==8706)cout<<"ID "<<systems<<" marks "<<m-1<<" orbits "<<n
   <<" residual "<<r<<" row nodes "<<ck-c0<<" complete "<<total-t0
   <<" feasible "<<feasible-f0<<" ternary "<<patterns-pat0<<" powers "<<steps-s0
   <<" leaves "<<leaves-l0<<" zero starts "<<gaps-g0<<" hits "<<hits-hit0<<endl;
 }
 assert(cin.eof()&&systems==17673);
 assert(checks==(only?1:17673));
 cout<<"Gram systems "<<systems<<" selected "<<checks<<" omitted "<<stopped
     <<" marked residue "<<marked<<" first check "<<first<<"\n";
 cout<<"row nodes "<<ck<<" complete K "<<total<<" dyadically feasible "<<feasible
     <<" ternary patterns "<<patterns<<"\n";
 cout<<"nodes "<<steps<<" largest level "<<max_e<<" leaves "<<leaves
     <<" zero starts "<<gaps<<" hits "<<hits<<endl;
 assert(hits==0);
}
