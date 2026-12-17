// Fixed and moving neutral columns. Eliminate extra entries over F_p for p=3,5,7.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Z=long long;
constexpr int N=19;
using Row=array<int,N>;
using Mat=array<Row,N>;
using Degree=array<int,5>;
int F[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
int primes[3]={3,5,7};
int residue(int x,int p){return (x%p+p)%p;}
int inv(int x,int p){for(int y=1;y<p;y++)if((x*y)%p==1)return y;assert(false);return 1;}
int degree_mask(const Degree&d,int p){
    int m=0;
    for(int i=0;i<5;i++)if(d[i]%p)m|=1<<i;
    return m;
}
struct Vec{
   Degree r{};
   vector<int> masks;
   void extend(int m){
       for(int z:masks)if((m&z)==z)return;
       masks.push_back(m); // increasing mask order
   }
};
struct Choice{
   Degree d;
   Vec *v[3];
   bool possible(bool fixed)const{
       return fixed||d[1]==d[2];
   }
   bool compatible()const{
       for(int x:v[0]->masks)
         for(int y:v[1]->masks)if(!(x&y))
           for(int z:v[2]->masks)if(!((x|y)&z))return true;
       return false;
   }
};
struct Test{
   int a,n,m,w[N];
   map<Degree, Vec> V[3];
   map<int,vector<Vec*>> groups[3];
   vector<Choice> choices;
   vector<Degree> remaining;
   Mat Q{},C{},B{};
   Row clear[2*N];
   Z count[10]{};
   int G(int i,int j){
        if(a==3)return F[i][j];
        return j==0?F[i][0]+F[i][1]:F[i][2];
   }
   bool init(){
        m=5+n-a;
        assert(m<=N);
        int tr=0,top=0;
        B={};
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int z=(i==j?16:0);
            for(int k=0;k<n;k++)z-=Q[i][k]*Q[k][j];
            if(i==j){tr+=z;if(i<a)top+=z;}
            if((z*w[i])%2)return false;
            B[i][j]=z;
        }
        assert(tr%16==0);
        if(!tr||top<2*(tr/16))return false;
        C={};
        for(int i=0;i<4;i++){
            for(int j=0;j<4;j++){
                int z=0;
                for(int k=0;k<a;k++)for(int h=0;h<a;h++)
                   z+=G(i,k)*Q[k][h]*G(j,h)/w[h];
                assert(!(z%2));C[i][j]=z/2;
            }
            C[i][4]=C[4][i]=4;
            for(int j=a;j<n;j++){
                int b=5+j-a;
                for(int k=0;k<a;k++){
                    C[i][b]+=G(i,k)*Q[k][j];C[b][i]+=Q[j][k]*G(i,k)/w[k];
                }
            }
        }
        for(int i=a;i<n;i++)for(int j=a;j<n;j++)C[5+i-a][5+j-a]=2*Q[i][j];
        return true;
   }
   bool parity(const Degree&d){
        if(a==2)return true;
        int h=d[4]/4,S=(1+d[1]+d[2]+d[3])/4;
        for(int l=0;l<8;l++){
            int u[3]={1+2*(l&1),1+(l&2),1+((l&4)>>1)};
            if((h+u[0]+u[1]+u[2])%4)continue;
            bool ok=true;
            for(int i=0;i<3;i++){
                int v=1+d[1+i]-2*S;
                for(int j=0;j<3;j++)v-=Q[i][j]*u[j];
                if(v%4)ok=false;
            }
            if(ok)return true;
        }
        return false;
   }
   void reduction(int lp){
       int p=primes[lp];
       Mat reduced{};
       int nr=0;
       // Transfer (16-Q^2) to the degree coordinates, clearing 2-powers:
       // (16-Q^2) diag((G^tG)^-1 G^t, 0, 1/2) d = 0.
       for(int i=0;i<n;i++){
           Row row{}; bool nz=false;
           for(int j=0;j<4;j++){
               int z=0;
               for(int k=0;k<a;k++)z+=B[i][k]*G(j,k)*(2/w[k]);
               nz|=(row[j]=residue(z,p))!=0;
           }
           for(int j=a;j<n;j++)nz|=(row[5+j-a]=residue(4*B[i][j],p))!=0;
           if(nz)reduced[nr++]=row;
       }
       for(auto&[t,U]:groups[lp]){
          for(Vec* v:U)v->masks.clear();
          if(a==2&&(bool(t&2)!=bool(t&4)))continue;
          for(int mask=0;mask<(1<<(m-5));mask++){
              auto S=t|(mask<<5);
              int r=nr;
              for(int i=0;i<nr;i++)clear[i]=reduced[i];
              for(int i=0;i<m;i++)if(!(S>>i&1)){
                  for(int j=0;j<m;j++)clear[r][j]=residue(C[i][j],p);
                  ++r;
              }
              int h=0;
              for(int j=5;j<m&&h<r;j++)if(S>>j&1){
                   int u=h;while(u<r&&!clear[u][j])++u;
                   if(u==r)continue;
                   swap(clear[h],clear[u]);
                   int z=inv(clear[h][j],p);
                   for(int i=h+1;i<r;i++)if(clear[i][j]){
                       int a=(p-clear[i][j])*z%p;
                       for(int k=0;k<5;k++)clear[i][k]=(clear[i][k]+a*clear[h][k])%p;
                       for(int k=j+1;k<m;k++)clear[i][k]=(clear[i][k]+a*clear[h][k])%p;
                   }
                   ++h;
              }
              for(Vec* v:U){
                 bool good=true;
                 for(int i=h;i<r;i++){
                     int z=0;
                     for(int j=0;j<5;j++)z+=v->r[j]*clear[i][j];
                     if(z%p){good=false;break;}
                 }
                 if(good)v->extend(mask);
              }
          }
       }
   }
   void solve(){
      ++count[0];if(!init())return;
      ++count[1];
      remaining.clear();
      for(int i=0;i<3;i++)reduction(i);
      for(const auto&c:choices)if(c.possible(a==3)&&parity(c.d)&&c.compatible())remaining.push_back(c.d);
      if(remaining.empty())return;
      ++count[2];count[3]+=remaining.size();
      cout<<a<<' '<<n;
      for(int i=0;i<n;i++)cout<<' '<<w[i];
      for(int i=0;i<n;i++)for(int j=0;j<n;j++)cout<<' '<<Q[i][j];
      cout<<' '<<remaining.size();
      for(auto d:remaining)for(int u:d)cout<<' '<<u;
      cout<<'\n';
   }
   void run(){
      ifstream file("principal.in");Degree d;
      while(file>>d[0]){
           for(int i=1;i<5;i++)file>>d[i];
           assert(file);
           Choice c{};c.d=d;
           for(int i=0;i<3;i++){
               Degree r{};int p=primes[i];
               for(int j=0;j<5;j++)r[j]=residue(d[j],p);
               auto&v=V[i][r];v.r=r;
               c.v[i]=&v;
           }
           choices.push_back(c);
      }
      assert(choices.size()==990);
      for(int i=0;i<3;i++){
          for(auto&[r,v]:V[i])groups[i][degree_mask(r,primes[i])].push_back(&v);
          cerr<<"p="<<primes[i]<<" sizes "<<V[i].size()<<' '<<groups[i].size()<<'\n';
      }
      while(cin>>a>>n){
            for(int i=0;i<n;i++)cin>>w[i];
            for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>Q[i][j];
            assert(cin);solve();
            
      }
      cerr<<"Total "<<count[0]<<' '<<count[1]<<' '<<count[2]<<' '<<count[3]<<'\n';
   }
};
int main(){Test t{};t.run();}
