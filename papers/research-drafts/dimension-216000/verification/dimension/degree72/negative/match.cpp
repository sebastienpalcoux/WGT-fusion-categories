
#include <bits/stdc++.h>
using namespace std;
using ll=long long;
constexpr int N=16;
using Vec=array<int,N>;using Mat=array<Vec,N>;
struct Info{int n;Vec m;Mat B;}; Info blocks[3000];
template<typename T>void fetch(T &x,int n){for(int i=0;i<n;i++)cin>>x[i];}
int k,n,q,mask,l;
Vec m,a,d,e,fullv;Mat B,H;
vector<int> low,A;
int sign(int x){return (x>0)-(x<0);}
int mo(ll x,int p){return (x%p+p)%p;}
vector<Vec> contacts;
Vec mul(const Vec& v,int p=0){
 Vec w{};
 for(int i:A){int x=0;for(int j:A)x+=H[i][j]*v[j];w[i]=p?x%p:x;}
 return w;
}
ll dot(const Vec& x,const Vec& y){ll t=0;for(int i:A)t+=ll(m[i])*x[i]*y[i];return t;}
// Use |A| powers, keeping only residues modulo 315 after the first.
int okmask;
bool modular(Vec v){
 for(int i=0;i<A.size();i++){
    auto p=dot(v,d);
    if(p%3)return false;
    if((dot(v,e)-3*p)%5)okmask&=2;
    if((dot(v,e)-3*p)%7)okmask&=1;
    v=mul(v,315);
 }
 return true;
}
long long counters[6];


// Signatures of g_A, and of the images of sets of contacts and candidate partner sets.
using Sig=array<ll,14>;
using Record=tuple<int,int,vector<Sig>,vector<Sig>>;
struct Group { map<Record,int> R[2]; };
map<Sig,Group> groups;
struct Set { int G,count,c2,diag; Vec v; };
vector<Set> req,opt;
int colors,esg;
int two_part(const Vec &x) {
    int g=0;
    for(int i:A)g=gcd(g,x[i]);
    return !g ? 0 : g&-g;
}
Sig key(Vec v,int type,int diagonal=0,int power=0,int count=0) {
    Sig result{type,diagonal,power,count};
    for(int b:{4,9}){
        ll t=dot(e,v),r=dot(d,v);
        result[b]=t;
        result[b+1]=dot(v,v);
        result[b+2]=mo(r,9);
        result[b+3]=mo((r-6*t)*(q==5?1:-1),35);
        result[b+4]=two_part(v);
        if(b==4)v=mul(v);
    }
    return result;
}

int stage;
map<Sig,int> permitted;
void publish(const Vec &g,int cost) {
    Sig h=key(g,12*l+esg);
    if(!stage){permitted[h]|=1<<(q==7);return;}
    if(permitted[h]!=3)return;
    vector<Sig> need,provide;
    for(auto &v:req)need.push_back(key(v.v,v.G,v.diag,v.c2,v.count));
    sort(need.begin(),need.end());
    for(auto &v:opt){
        Sig z=key(v.v,0,v.diag,v.c2,v.count);
        for(int b:{15,21,75,147})if(v.G%(b*v.c2)==0){
            z[0]=b*v.c2;
            provide.push_back(z);
        }
    }
    sort(provide.begin(),provide.end());
    provide.resize(unique(provide.begin(),provide.end())-provide.begin());
    if(provide.empty())return;
    int &c=groups[h].R[q==7][{colors,okmask,need,provide}];
    if(!c||cost<c)c=cost;
}
bool matches(const Record& a,const Record& b) {
    const auto &offered=get<3>(b);
    for(const auto &w:get<2>(a))
        if(!binary_search(offered.begin(),offered.end(),w))return false;
    return true;
}
void finish() {
    ll found=0,pairs=0,stored=0;
    for(auto &[id,L]:groups) {
        stored+=L.R[0].size()+L.R[1].size();
        for(auto &[a,u]:L.R[0])for(auto &[b,v]:L.R[1]){
            if(u+v>35)continue;
            if((get<0>(a)|get<0>(b))!=3)continue;
            if((get<0>(a)|get<1>(b))!=3||(get<1>(a)|get<0>(b))!=3)continue;
            pairs++;
            if(matches(a,b)&&matches(b,a))found++;
        }
    }
    cout<<"records "<<counters[5]<<" grouped "<<stored<<" pairs "<<pairs<<" final "<<found<<'\n';
    assert(!found);
}


void bundles(){
  req.clear();opt.clear();colors=0;
  for(int i:A){if(a[i]%5)colors|=1;if(a[i]%7)colors|=2;}
  int have=0;map<int,int> need;
  for(int i=0;i<n;i++)if(!mo(a[i],3)){
     if(!mo(a[i],35))have|=1<<i;else need[abs(a[i])]|=1<<i;
  }
  auto add=[&](int y,vector<Set>&s){
    Set v{};
    for(int i=0;i<n;i++)if(y>>i&1){
       v.count+=m[i];v.G=gcd(v.G,a[i]);int p=(a[i]&1)?1:2;
       if(v.c2&&v.c2!=p)return;v.c2=p;
       int sg=mo(a[i]/3,3)==1?1:-1;
       for(int j=0;j<n;j++)v.v[j]+=B[j][i]*sg;
    }
    for(int i=0;i<n;i++)if(y>>i&1)v.diag+=m[i]*v.v[i]*(mo(a[i]/3,3)==1?1:-1);
    s.push_back(v);
  };
  for(auto [D,u]:need)add(u,req);
  for(int t=have;t;t=(t-1)&have)add(t,opt);
}

void work(int cost){
 counters[2]++;
 auto g=mul(e);
 ll E=dot(g,e);if(!E||E>414||E*E>18*dot(g,g))return;
 counters[3]++;
 okmask=3;
 if(!modular(g))return;
 counters[4]++;
 for(auto &v:contacts)if(!modular(v))return;
 counters[5]++;

 publish(g,cost);
}
void ell(int idx,int sg,int cost){
    if(idx==A.size()){work(cost);return;}
    int i=A[idx];
    int s=sg*(mo(d[i],3)==1?1:-1);
    for(int k:{1,-2,4,-5}){
       int c=cost+m[i]*k*k;
       if(c>33)break;
       e[i]=s*k;ell(idx+1,sg,c);
    }
    e[i]=0;
}
void select(){
 counters[0]++;
 low.clear();contacts.clear();map<int,Vec> V;
 for(int i=0;i<n;i++){
    d[i]=2*a[i];
    if(a[i]%3)low.push_back(i);
    if(a[i]%35&&a[i]%3==0){
        auto &x=V[abs(a[i])];
        for(int j=0;j<n;j++)x[j]+=B[j][i]*sign(a[i]);
    }
    int t=0;for(int j=0;j<n;j++)t+=B[i][j]*a[j];
    fullv[i]=mo(ll(t)*a[i],3);
    for(int j=0;j<n;j++)H[i][j]=8*(i==j)+2*B[i][j];
 }
 for(auto &x:V)contacts.push_back(x.second);
 for(unsigned b=1;b<(1u<<low.size());b++){
    A.clear();mask=0;
    // f tests transport of the neutral degrees, with weight 1/2 also on wild pairs in an extended block.
    int f=-1,w=0;
    for(int j=0;j<low.size();j++)if(b>>j&1){
        int i=low[j];
        if(f!=-1&&f!=fullv[i]){w=0;break;}
        f=fullv[i];A.push_back(i);mask|=1<<i;
        w+=m[i];
    }
    if(w<2)continue;
    bool ok=true;l=-1;
    for(int i=0;i<n;i++){
        int t=0;for(int j:A)t+=B[i][j]*a[j];
        if(!mo(a[i],3)&&t%3){ok=false;break;}
        if(mask>>i&1){
            int c=mo(2LL*t*a[i],3);
            if(l!=-1&&l!=c){ok=false;break;}l=c;
        }
    }
    if(!ok)continue;
    counters[1]++;
    bundles();if(!opt.size())continue;esg=1;ell(0,1,0);esg=-1;ell(0,-1,0);
 }
}
using L=long long;
using I=__int128;
int rank0[1<<N];
// Fraction-free elimination. All principal minors are at most 12^15.
void ranks(){
 L A[N][N];
 for(int mask=1;mask<(1<<n);mask++){
    int id[N],s=0;
    for(int i=0;i<n;i++)if(mask>>i&1)id[s++]=i;
    for(int i=0;i<s;i++)for(int j=0;j<s;j++)
       A[i][j]=B[id[i]][id[j]]+4*(i==j);
    int r=0;L D=1;
    for(int j=0;j<s;j++){
       L d=A[j][j];if(!d)continue;
       assert(d>0);
       for(int i=j+1;i<s;i++)for(int l=j+1;l<s;l++){
           I v=I(A[i][l])*d-I(A[i][j])*A[j][l];
           assert(v%D==0);A[i][l]=v/D;
       }
       D=d;r++;
    }
    rank0[mask]=r;
 }
}

bool coupled(int p){
    int U=0,V=0;
    for(int i=0;i<n;i++)if(a[i]%p){
        if(a[i]%3)U|=1<<i;else V|=1<<i;
    }
    return rank0[U|V]<rank0[U]+rank0[V];
}

// A singleton neutral high position with a rank-one or rank-two wild part.
bool wild(){
   if(k>=2000)return true;
   int Y=n-1;
   if(m[Y]!=1||B[Y][Y]!=0)return true;
   for(int j=0;j<Y;j++)if(a[j]%2==0)return true;
   Mat Q{};
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
      Q[i][j]=32*(i==j)+4*B[i][j];
      for(int t=0;t<n;t++)Q[i][j]-=B[i][t]*B[t][j];
   }
   if(Q[Y][Y]!=8)return true;
   
   vector<int> diff;bool spare=false;
   for(int i=0;i<Y;i++){
      if(Q[i][i]*8!=Q[i][Y]*Q[Y][i])diff.push_back(i);
      else if(m[i]==1&&Q[i][Y]==4)spare=true;
   }
   if(diff.size()){
      if(diff.size()!=2||!spare)return true;
      for(int i:diff)if(Q[i][Y]!=4||m[i]!=1)return true;
      for(int i=0;i<n;i++)for(int j=0;j<n;j++){
          int v=(i==diff[0])-(i==diff[1]),w=(j==diff[0])-(j==diff[1]);
          if(Q[i][j]*8!=Q[i][Y]*Q[Y][j]+128*v*w)return true;
      }
   }

   Vec b{};
   for(int i=0;i<n;i++){
      b[i]=-4*a[i];for(int j=0;j<n;j++)b[i]+=B[i][j]*a[j];
   }
   for(int u=-3675;u<=3675;u+=35)if(u&&3675%u==0){
      bool good=true;
      
      for(int i=0;i<n;i++)if(diff.empty()||(i!=diff[0]&&i!=diff[1]))if((2*b[i]+u*Q[i][Y])%(64*(i==Y?a[i]/2:a[i])))good=false;
      if(!diff.empty()){
         int i=diff[0],j=diff[1];assert(a[i]==a[j]);
         if((2*b[i]+2*b[j]+8*u)%(64*a[i]))good=false;
      }

      if(good)return true;
   }
   return false;
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 while(cin>>k&&k!=-1){
    cin>>n;assert(n<N);auto &X=blocks[k];X.n=n;fetch(X.m,n);
    for(int i=0;i<n;i++)fetch(X.B[i],n);
 }
 
 vector<pair<int,Vec>> rows;
 while(cin>>k){
    if(k<0)break;
    n=blocks[k].n;assert(n);fetch(a,n);assert(cin);rows.push_back({k,a});
 }
 for(stage=0;stage<2;stage++){
  memset(counters,0,sizeof counters);
  long long nrows=0;int last=-1;
 for(auto &[id,x]:rows){
    k=id;a=x;
    auto &X=blocks[k];n=X.n;m=X.m;B=X.B;
    
    if(k!=last){ranks();last=k;}
    nrows++;
    bool left=coupled(5),right=coupled(7);
    assert(!(left&&right));
    if(!left&&!right)continue;
    q=left?5:7;
    bool partner=false;for(int i=0;i<n;i++)if(a[i]%105==0)partner=true;
    if(partner&&wild())select();
  }
  if(!stage)cout<<"rows "<<nrows<<" selected "<<counters[0]
      <<" intersections "<<counters[1]<<" with ell "<<counters[2]<<'\n';
 }
 finish();
}
