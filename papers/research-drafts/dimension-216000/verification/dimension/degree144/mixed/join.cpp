
#include <bits/stdc++.h>
using namespace std;
using ll=long long;
constexpr int N=16;
using Vec=array<int,N>;using Mat=array<Vec,N>;
struct Info{int n;Vec m;Mat B;}; Info blocks[3000];
template<typename T>void fetch(T &x,int n){for(int i=0;i<n;i++)cin>>x[i];}
int k,n,q,mask,l;
Vec m,a,d,e,fullv;Mat B,H;
vector<int> low,A,Y;
int color(int r){r=abs(r);return r==14||r==98?5:r==10||r==50?7:0;}
int sign(int x){return (x>0)-(x<0);}
int mo(ll x,int p){return (x%p+p)%p;}
vector<Vec> contacts;
Vec mul(const Vec& v,int p=0){
 Vec w{};
 for(int i:A){int x=0;for(int j:A)x+=H[i][j]*v[j];w[i]=p?x%p:x;}
 return w;
}
ll dot(const Vec& x,const Vec& y){ll t=0;for(int i:A)t+=ll(m[i])*x[i]*y[i];return t;}
// Use |A| powers, keeping only residues modulo 9q after the first.
bool modular(Vec v){
 for(int i=0;i<A.size();i++){
    auto p=dot(v,d);
    if(p%3 || (dot(v,e)-3*p)%q)return false;
    v=mul(v,9*q);
 }
 return true;
}
long long counters[6];
void publish(int E,int cost){
    
    vector<int> out,in;
    for(int i=0;i<n;i++) if(!(a[i]%3)) for(int t=0;t<m[i];t++) (a[i]%35?out:in).push_back(i);
    auto canon=[&](vector<int> &v){
        sort(v.begin(),v.end(),[](int i,int j){return abs(a[i])<abs(a[j]);});
        cout<<' '<<v.size();for(int i:v)cout<<' '<<abs(a[i]);
        if(v.size()==1){
            int i=v[0];int c=mo(a[i]/3,3)==1?1:-1;
            Vec u{};for(int j:A) u[j]=c*B[j][i];
            cout<<' '<<mo(dot(d,u),9);
        }
    };
    cout<<E<<' '<<q<<' '<<l<<' '<<cost;
    canon(out);canon(in);cout<<'\n';
}
void work(int cost){
 counters[2]++;
 auto g=mul(e);
 ll E=dot(g,e);if(!E||E>414||E*E>18*dot(g,g))return;
 counters[3]++;
 if(!modular(g))return;
 counters[4]++;
 for(auto &v:contacts)if(!modular(v))return;
 counters[5]++;

 publish(E,cost);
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
    for(int j=0;j<n;j++)H[i][j]=16*(i==j)-2*B[i][j];
 }
 for(auto &x:V)contacts.push_back(x.second);
 for(unsigned b=1;b<(1u<<low.size());b++){
    A.clear();Y.clear();mask=0;
    // f tests transport of the neutral degrees, with weight 1/2 also on wild pairs in an extended block.
    int f=-1,w=0;
    for(int j=0;j<low.size();j++)if(b>>j&1){
        int i=low[j];
        if(f!=-1&&f!=fullv[i]){w=0;break;}
        f=fullv[i];A.push_back(i);mask|=1<<i;
        if(color(a[i]))Y.push_back(i);
        w+=m[i];
    }
    if(!Y.size()||w<2)continue;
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
    ell(0,1,0);ell(0,-1,0);
 }
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 while(cin>>k&&k!=-1){
    cin>>n;assert(n<N);auto &X=blocks[k];X.n=n;fetch(X.m,n);
    for(int i=0;i<n;i++)fetch(X.B[i],n);
 }
 long long nrows=0;
 while(cin>>k){
    if(k<0)break;
    auto &X=blocks[k];n=X.n;m=X.m;B=X.B;
    assert(n);fetch(a,n);if(!cin)break;
    q=0;bool partner=false,own=false;
    for(int i=0;i<n;i++){
       if(color(a[i])){assert(!q||q==color(a[i]));q=color(a[i]);}
       if(a[i]%105==0)partner=true;
    }
    assert(q);
    for(int i=0;i<n;i++)if(a[i]%q&&a[i]%3==0)own=true;
    nrows++;
    if(own&&partner)select();
    if(nrows%5000==0){
       cerr<<k<<' '<<nrows<<"  ";for(int j=0;j<6;j++)cerr<<counters[j]<<' ';cerr<<'\n';
       cout<<flush;
    }
 }
 cerr<<k<<' '<<nrows<<"  ";for(int j=0;j<6;j++)cerr<<counters[j]<<' ';cerr<<'\n';
}

