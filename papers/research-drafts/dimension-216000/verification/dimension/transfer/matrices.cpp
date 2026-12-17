// Join rows of F with the given orbit lengths, doubled high columns, Y and Z.
// A is the orbit compression C. R stores 6(81 I - C^2) diag(s,t)^{-1}.
// C^3=81 C implies sum_j s_j R_jj is an integral multiple of 486.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <fstream>
#include <string>
#include <vector>
using namespace std;
using Z=long long;
constexpr int N=6,M=N+N;
using Row=array<int,N>;
struct Search{
 int r,c,m,s[M],A[M][M],R[M][M],U[N][N],Y[N][N],Z[N][N],ord[M];
 vector<Row> options[N];
 long long nodes=0,count=0;
 bool same[N][N];
 void rows(int i,int j,Row &x,int cost){
   if(j==r){
     for(int h=0;h<c;h++){
       if(inner_product(U[h],U[h]+r,x.begin(),0)!=3*Y[h][i])return;
       if(inner_product(Y[h],Y[h]+r,x.begin(),0)!=Z[h][i])return;
     }
     options[i].push_back(x);return;
   }
   assert(0<=j&&j<N);
   for(int v=s[j]-30;v<=23;v+=3){
      if(s[i]*v%s[j] || 2*v%s[j]) continue;
      int q=6/s[j]*v*v;
      if(q>cost)continue;
      x[j]=v;rows(i,j+1,x,cost-q);
   }
 }
 void leaf(){
    int trace=0;
    for(int i=0;i<m;i++)trace+=s[i]*R[i][i];
    if(trace%486)return;
    for(int i=0;i<m;i++)for(int j=0;j<m;j++){
       int z=0;for(int k=0;k<m;k++)z+=A[i][k]*R[k][j];
       if(z)return;
    }
    count++;
    cout<<r<<" "<<c;
    for(int i=0;i<m;i++)cout<<" "<<s[i];
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)cout<<" "<<A[i][j];
    cout<<"\n";
 }
 void join(int t){
    nodes++;
    if(t>=r){leaf();return;}
    int i=ord[t];
    for(auto &x:options[i]){
      bool ok=true;
      for(int j=0;j<t;j++){
        int v=ord[j];
        if(s[i]*x[v]!=s[v]*A[v][i]){ok=false;break;}
      }
      if(!ok)continue;
      for(int j=t+1;j<r && ok;j++)for(int k=j+1;k<r;k++){
         int u=ord[j],v=ord[k];
         if(same[u][v]&& x[u]>x[v]){
            bool equal=true;
            for(int l=0;l<t;l++)if(A[ord[l]][u]!=A[ord[l]][v])equal=false;
            if(equal){ok=false;break;}
         }
      }
      if(!ok)continue;
      copy_n(x.begin(),r,A[i]);
      int cost=486/s[i];
      for(int j=0;j<m;j++)cost-=6/s[j]*A[i][j]*A[i][j];
      assert(cost>=0);R[i][i]=cost;
      for(int k=0;k<t+c;k++){
        assert(0<=k&&k<M);
        int j=k<t?ord[k]:r+k-t;
        int z=0;for(int q=0;q<m;q++)z-=6/s[q]*A[i][q]*A[j][q];
        if(z*z>cost*R[j][j]){ok=false;break;}
        R[i][j]=R[j][i]=z;
      }
      if(ok)join(t+1);
    }
 }
 void run(bool mixed){
   int sys=0;long long total=0;
   while(cin>>r>>c){
     ++sys;assert(0<r&&r<=N&&0<c&&c<=N);m=r+c;
     fill_n(s,m,0);for(int i=0;i<m;i++)cin>>s[i];
     for(auto P:{U,Y,Z})for(int h=0;h<c;h++)for(int i=0;i<r;i++)cin>>P[h][i];
     assert(cin);
     for(int i=0;i<m;i++)fill_n(A[i],m,0);
     for(int h=0;h<c;h++)for(int i=0;i<r;i++){
       A[i][h+r]=3*s[h+r]*U[h][i]/2;A[h+r][i]=3*s[i]*U[h][i]/2;
     }
     for(int i=r;i<m;i++)for(int j=r;j<m;j++){
        int z=(i==j?486/s[i]:0);
        for(int k=0;k<r;k++)z-=6/s[k]*A[i][k]*A[j][k];
        R[i][j]=z;
     }
     for(int i=0;i<r;i++){
       Row x{};int Q=486/s[i];
       for(int j=r;j<m;j++)Q-=6/s[j]*A[i][j]*A[i][j];
       options[i].clear();rows(i,0,x,Q);ord[i]=i;
       for(int j=0;j<r;j++){
         bool z=s[i]==s[j];
         for(int h=0;h<c;h++)if(U[h][i]!=U[h][j]||Y[h][i]!=Y[h][j])z=false;
         same[i][j]=z;
       }
     }
     stable_sort(ord,ord+r,[&](int i,int j){return options[i].size()<options[j].size();});
     nodes=count=0;join(0);
     total+=count;
   }
   cerr<<"Orbit matrices "<<total<<"\n";
   assert(sys==(mixed?135:97) && total==(mixed?1141:1102));
 }
};
int main(int argc,char **argv){assert(argc==2);Search x{};x.run(string(argv[1])=="mixed");}
