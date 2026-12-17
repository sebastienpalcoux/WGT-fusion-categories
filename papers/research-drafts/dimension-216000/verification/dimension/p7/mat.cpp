// Weighted neutral compression in a positive quotient of dyadic valuation seven.
// Q = C/2 in the invariant block complement. R = diag(weights).
// H = 8 (16 I - Q^2) R^{-1}. A final vanishing QH is equivalent to the cubic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Z=long long;
constexpr int N=16;
using Row=array<int,N>;
using Tri=array<array<int,3>,3>;
struct Opt{Row q{},h{};};
struct Test{
    int a,n,w[N]; // a upper coordinates, n total
    Row Q[N],H[N];
    vector<Opt> opts[N];
    Z counts[N+2]{}, leaves=0, inputs=0;
    int order[N+2];
    bool same[N][N];
    int cost(const Row&x,const Row&y){
        int z=0;
        for(int k=0;k<n;k++)z+=8/w[k]*x[k]*y[k];
        return z;
    }
    bool valid(const Tri&R){
        int p=R[0][0],q=R[0][1],s=R[1][1];
        int d=p*s-q*q;
        if(p<0||s<0||d<0)return false;
        if(a==2)return true;
        int x=R[0][2],y=R[1][2],z=R[2][2];
        if(z<0||x*x>p*z||y*y>s*z)return false;
        return (Z)d*z+2LL*q*x*y>=(Z)p*y*y+(Z)s*x*x;
    }
    bool subtract(Tri&g,const Row&h,int weight){
        for(int i=0;i<a;i++){
            for(int j=i;j<a;j++)g[i][j]-=weight*h[i]*h[j];
        }
        return valid(g);
    }
    void rows(int i,int j,Opt&v,const Tri&g,int q){
        if(q<0)return;
        if(!q||j==n){
            for(int k=0;k<a;k++){
                int z=v.h[k]=-cost(Q[k],v.q);
                if(z*z>q*H[k][k])return;
            }
            v.h[i]=q;
            auto b=g;
            if(subtract(b,v.h,w[i]))opts[i].push_back(v);
            return;
        }
        rows(i,j+1,v,g,q);
        int h=w[j]*(w[i]==1||w[j]==1?2:1);
        for(int b:{-h,h}){
            v.q[j]=b;rows(i,j+1,v,g,q-(8/w[j])*h*h);
        }
        v.q[j]=0;
    }
    void leaf(){
        int tr=0;
        for(int i=0;i<n;i++)tr+=w[i]*H[i][i];
        if(tr%128)return;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int z=0;
            for(int k=0;k<n;k++)z+=Q[i][k]*H[k][j];
            if(z)return;
        }
        ++leaves;
        cout<<a<<' '<<n;
        for(int i=0;i<n;i++)cout<<' '<<w[i];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)cout<<' '<<Q[i][j];
        cout<<'\n';
    }
    void join(int t,const Tri&g){
        counts[t]++;
        if(t==n){
            for(int i=0;i<a;i++)for(int j=i;j<a;j++)if(g[i][j])return;
            leaf();return;
        }
        int i=order[t];
        for(auto&opt:opts[i]){
            const auto&v=opt.q;
            bool ok=true;
            for(int k=a;k<t;k++){
                int j=order[k];
                if(w[i]*v[j]!=w[j]*Q[j][i]){ok=false;break;}
            }
            if(!ok)continue;
            for(int u=t+1;u<n&&ok;u++)for(int z=u+1;z<n;z++){
                int j=order[u],k=order[z];
                if(same[j][k]&&v[j]>v[k]){
                    bool eq=true;
                    for(int b=a;b<t;b++)if(Q[order[b]][j]!=Q[order[b]][k]){eq=false;break;}
                    if(eq){ok=false;break;}
                }
            }
            if(!ok)continue;
            Tri r=g;if(!subtract(r,opt.h,w[i]))continue;
            Q[i]=v;H[i][i]=opt.h[i];
            for(int k=0;k<t;k++){
                int j=order[k];
                int z=k<a?opt.h[j]:-cost(v,Q[j]);
                if(z*z>H[i][i]*H[j][j]){ok=false;break;}
                H[i][j]=H[j][i]=z;
            }
            if(ok)join(t+1,r);
        }
    }
    void solve(){
        for(int i=0;i<n;i++)order[i]=i;
        Tri rem{};
        for(int i=0;i<a;i++)for(int j=0;j<a;j++){
            H[i][j]=(i==j?128/w[i]:0)-cost(Q[i],Q[j]);
            rem[i][j]=128*H[i][j];
        }
        for(int i=0;i<a;i++)if(!subtract(rem,H[i],w[i]))return;
        for(int i=a;i<n;i++){
            opts[i].clear();
            Opt v;v.q=Q[i];
            rows(i,a,v,rem,128/w[i]-cost(v.q,v.q));
            if(opts[i].empty())return;
            for(int j=a;j<n;j++){
                bool eq=w[i]==w[j];
                for(int k=0;k<a;k++)if(Q[k][i]!=Q[k][j])eq=false;
                same[i][j]=eq;
            }
        }
        stable_sort(order+a,order+n,[&](int i,int j){return opts[i].size()<opts[j].size();});
        join(a,rem);
    }
    void run(){
        while(cin>>a>>n){
            n+=a;++inputs;
            assert(n<=N);
            for(int i=0;i<n;i++){Q[i].fill(0);H[i].fill(0);}
            for(int i=0;i<a;i++){
                cin>>w[i];
                for(int j=0;j<a;j++)cin>>Q[i][j];
            }
            for(int i=a;i<n;i++){
                cin>>w[i];
                for(int j=0;j<a;j++){
                    int x;cin>>x;Q[i][j]=2*x;Q[j][i]=w[i]*2*x/w[j];
                }
            }
            assert(cin);
            solve();

        }
        cerr<<"total "<<inputs<<" starts "<<leaves<<" matrices\n";
        for(int i=2;i<=N;i++)cerr<<' '<<counts[i];
        cerr<<"\n";
    }
};
int main(){Test t{};t.run();}
