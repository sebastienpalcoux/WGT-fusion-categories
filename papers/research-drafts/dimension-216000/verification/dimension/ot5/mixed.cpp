// Mixed nonprincipal ternary blocks, at most six low orbits.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
#include <map>
#include <string>
using namespace std;
using Z=long long;
using U=unsigned long long;
constexpr int R=6,H=6,M=9800,MAX=9*M+1;
using Mat=array<int,R*R>;
bool oriented;
struct Data{
 vector<int> high,low;
 bool allowed[2*M+1]{};
 U target=0, div[2][2*MAX+1]{};
 void initialize(){
  for(int d=3;d<=M;d++)if(M%d==0 && d%8){
    int u=d%3==1?d:-d;
    U b=1ULL<<high.size();
    high.push_back(u);
    if(d%4 && d%35 && (oriented||d%5))target|=b;
    for(int z=-MAX/(27*d);z<=MAX/(27*d);z++)
       for(int s:{1,-1}){
           int q=z*27*d;
           if(!oriented || (q-s*9*u)%35==0)div[s==1][MAX+q]|=b;
       }
    if(d!=10&&d!=14&&d!=50&&d!=98&&(d%2==0)+(d%5==0)+(d%7==0)>=2){
       low.push_back(u);allowed[M+u]=true;
    }
  }
  assert(low.size()==16 && high.size()==25 && __builtin_popcountll(target)==(oriented?8:4));
 }
} D;
Z count0[16]{};
struct Scan{
 int r,c,w,k,s[R],t[H],u[H][R],J[H][R],B[H][R];
 int a[R],h[H],first,piv,order[R],ind[H],lhs[R],ord[R],sig;
 U candidates[H];
 vector<Mat> F;const Mat *cur;
 unsigned bucket[2*MAX+1]{};
 void leaf(){
   ++count0[7];
   cout<<r<<" "<<c<<" "<<w<<" "<<sig;
   for(int i=0;i<r;i++)cout<<" "<<s[i]<<" "<<a[i];
   for(int j=0;j<k;j++)cout<<" "<<t[j]<<" "<<h[j];
   for(int i=0;i<r*r;i++)cout<<" "<<(*cur)[i];
   for(int j=0;j<k;j++)for(int i=0;i<r;i++)cout<<" "<<u[j][i];
   cout<<"\n";
 }
 // lhs starts at F a / 9. Each high assignment adds the weighted column.
 void rec_h(int n){
    int j=ind[n];
    for(U set=candidates[j];set;set&=set-1){
        int z=h[j]=D.high[__builtin_ctzll(set)];
        if(n==k-1){
          ++count0[6];
          bool good=true;
          for(int p=0;p<r;p++){
             int i=ord[p];
             if((lhs[i]+B[j][i]*z)%(9*a[i])){good=false;break;}
          }
          if(good)leaf();
        }else{
          for(int i=0;i<r;i++)lhs[i]+=B[j][i]*z;
          rec_h(n+1);
          for(int i=0;i<r;i++)lhs[i]-=B[j][i]*z;
        }
    }
 }
 void assigned(){
   ++count0[1];
   bool small=false,A=false,Btype=false;
   for(int i=0;i<r;i++){if(a[i]%4)small=true;if(a[i]%7)A=true;if(a[i]%5)Btype=true;}
   if(!small || (oriented ? !(A||Btype) : !(A&&Btype)))return;
   int q[H];
   for(int j=0;j<k;j++){
      q[j]=inner_product(J[j],J[j]+r,a,0);
      if(j>=c && q[j]!=0)return;
      if(q[j]%27)return;
      assert(abs(q[j])<MAX);
   }
   ++count0[2];
   for(sig=oriented?-1:0;sig<=(oriented?1:0);sig+=2){
      bool ok=true;
      for(int j=0;j<k;j++){
         U m=D.div[sig==1][MAX+q[j]];
         if(j<first)m&=~D.target;
         if(j==first)m&=D.target;
         if(!m){ok=false;break;}
         candidates[j]=m;
      }
      if(!ok)continue;
      ++count0[3];
      for(int j=0;j<k;j++){
         int i=j,n=__builtin_popcountll(candidates[j]);
         while(i&&__builtin_popcountll(candidates[ind[i-1]])>n){ind[i]=ind[i-1];--i;}
         ind[i]=j;h[j]=D.high[__builtin_ctzll(candidates[j])];
      }
      for(int j=0;j<r;j++){
         int i=j;
         while(i&&abs(a[ord[i-1]])<abs(a[j])){ord[i]=ord[i-1];--i;}
         ord[i]=j;
      }
      for(auto &f:F){
         ++count0[4];
         bool good=true;
         for(int i=0;i<r;i++){
            int z=inner_product(a,a+r,f.begin()+i*r,0);
            if(z%9){good=false;break;}
            lhs[i]=z/9;
            int y=lhs[i]-sig*a[i];for(int j=0;j<k;j++)y+=B[j][i]*h[j];
            if(oriented && y%35){good=false;break;}
         }
         if(!good)continue;
         ++count0[5];cur=&f;rec_h(0);
      }
   }
 }
 void rec(int n,int sum){
    int i=order[n]; int b=J[piv][i];
    if(n==r-1){
       ++count0[0];
       if(w){
         if(sum%b)return;
         int z=-sum/b;if(abs(z)>M||!D.allowed[z+M])return;
         a[i]=z;assigned();
       }else{
         assert(abs(sum)<MAX);
         for(unsigned o=bucket[MAX+sum];o;o&=o-1){
            a[i]=D.low[__builtin_ctz(o)];
            assigned();
         }
       }
       return;
    }
    for(int x:D.low){a[i]=x;rec(n+1,sum+b*x);}
 }
 void run(const vector<int>&desc,const vector<Mat>&forms){
    F=forms;int p=0;
    r=desc[p++];c=desc[p++];w=desc[p++];k=c+w;
    assert(2<=r&&r<=R&&c>=1&&k<=H);
    for(int i=0;i<r;i++)s[i]=desc[p++];
    for(int j=0;j<k;j++)t[j]=desc[p++];
    for(int j=0;j<k;j++)for(int i=0;i<r;i++){
       u[j][i]=desc[p++];
       J[j][i]=u[j][i]*s[i]/2;B[j][i]=u[j][i]*t[j]/2;
       assert(J[j][i]*2==u[j][i]*s[i]&&B[j][i]*2==u[j][i]*t[j]);
    }
    // first is the first target high orbit. The final low degree
    // is determined by a zero equation or restricted using its allowed sum.
    for(first=0;first<c;first++){
       piv=w?c:first;
       int last=-1;
       for(int i=0;i<r;i++){
          order[i]=i;
          if(w ? J[piv][i]!=0 : J[piv][i]%3!=0)last=i;
       }
       assert(last>=0);swap(order[last],order[r-1]);
       if(!w){
          fill_n(bucket,2*MAX+1,0);
          int b=J[piv][last];
          for(int z=-MAX;z<=MAX;z++)if((D.div[0][MAX+z]|D.div[1][MAX+z])&D.target){
             for(int i=0;i<16;i++){
                int u=z-b*D.low[i];
                if(abs(u)<MAX)bucket[MAX+u]|=1U<<i;
             }
          }
       }
       rec(0,0);
    }
 }
};
int main(int argc,char **argv){
 assert(argc==2);string mode=argv[1];
 oriented=mode=="oriented";assert(oriented || mode=="both");
 D.initialize();
 map<vector<int>,vector<Mat>> systems;
 int r,c,w;
 while(cin>>r>>c>>w){
    vector<int> desc{r,c,w};int x;
    for(int i=0;i<r+c+w;i++){cin>>x;desc.push_back(x);}
    Mat f{};for(int i=0;i<r*r;i++)cin>>f[i];
    for(int i=0;i<(c+w)*r;i++){cin>>x;desc.push_back(x);}
    assert(cin);systems[desc].push_back(f);
 }
 int s=0;
 for(auto &g:systems){
   Scan v{};v.run(g.first,g.second);
   ++s;
 }
 cerr<<"At most six low orbits, degree assignments "<<count0[7]<<"\n";
 assert(s==134 && count0[7]==(oriented?72:0));
}
