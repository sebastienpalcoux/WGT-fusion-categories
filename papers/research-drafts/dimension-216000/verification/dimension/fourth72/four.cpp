// Minimum dyadic valuation one, fourth form at degree 72.
// The input consists of the 1337 matrices on the neutral dyadic orbits.
// The assignment recursions run through signed sets A, ell and R.
// All row reductions use exact arithmetic in F_5 or F_7.
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;

constexpr int N=16;
using V=array<int,N>;
using M=array<V,N>;
int m,n,low,all;
V w,ell,signs;
M B,H;
int mod(int x,int p){int r=x%p;return r<0?r+p:r;}
int inverse(int x,int p){for(int y=1;y<p;y++)if((x*y)%p==1)return y;assert(false);return 0;}
int dot(const V& a,const V& b){int x=0;for(int i=0;i<n;i++)x+=a[i]*b[i];return x;}

long long matrices,subsets,vectors,filtered;
map<tuple<int,int,int,int,int>,long long> number;
// E comprises the positions where a ternary exception is still possible.
int A,E,cost,lambda3;
struct Extension {
    M a;
    int p,r;
    void setup(int prime,int eigen,int mask){
        p=prime;r=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
           a[i][j]=mod(B[i][j]-eigen*(i==j),p);
        for(int j=0;j<n;j++)if(mask>>j&1){
           int i=r;while(i<n&&!a[i][j])i++;
           if(i==n)continue;
           swap(a[i],a[r]);
           int t=inverse(a[r][j],p);
           for(int l=r+1;l<n;l++)if(a[l][j]){
               int f=a[l][j]*t%p;
               for(int b=0;b<n;b++)a[l][b]=mod(a[l][b]-f*a[r][b],p);
           }
           r++;
        }
    }
    bool test()const{
        for(int i=r;i<n;i++)if(dot(a[i],ell)%p)return false;
        return true;
    }
};
Extension ext[2][2];
bool extend(int p,int t,int e){
    Extension a{};
    a.setup(p,t,e);
    return a.test();
}

// Homogeneous linear system for x supported on R, with optional
// vanishing requirements for Bx on additional low labels.
struct System {
    int p,rank,s;
    V idx,lead,free;
    V rows[2*N];
    bool setup(int prime,int code,int R,int extra){
        p=prime;s=rank=0;
        for(int i=0;i<n;i++)if(R>>i&1)idx[s++]=i;
        int h=0;
        if(code==5)for(int i=0;i<n;i++){
           for(int j=0;j<s;j++)rows[h][j]=mod(H[i][idx[j]],p);
           h++;
        }
        int eigen=code==1?8:4;
        for(int i=0;i<n;i++)if(code==1||((R|extra)>>i&1)){
           for(int j=0;j<s;j++)
               rows[h][j]=mod(B[i][idx[j]]-eigen*(i==idx[j]),p);
           h++;
        }
        for(int j=0;j<s;j++){
            int i=rank;while(i<h&&!rows[i][j])i++;
            if(i==h){free[j-rank]=j;continue;}
            swap(rows[rank],rows[i]);
            int t=inverse(rows[rank][j],p);
            for(int b=j;b<s;b++)rows[rank][b]=rows[rank][b]*t%p;
            for(i=0;i<h;i++)if(i!=rank&&rows[i][j]){
                int f=rows[i][j];
                for(int b=j;b<s;b++)rows[i][b]=mod(rows[i][b]-f*rows[rank][b],p);
            }
            lead[rank++]=j;
        }
        if(rank==s)return false;
        for(int i=0;i<rank;i++){
            bool good=false;
            for(int j=0;j<s-rank;j++)if(rows[i][free[j]])good=true;
            if(!good)return false;
        }
        return true;
    }
    template<class F> void generate(F visit)const{
        V x{};
        auto loop=[&](auto&&loop,int a)->void{
            if(a==s-rank){
                for(int i=0;i<rank;i++){
                    int v=0;
                    for(int j=0;j<s-rank;j++)v+=rows[i][free[j]]*x[idx[free[j]]];
                    int y=mod(-v,p);if(!y)return;
                    x[idx[lead[i]]]=y;
                }
                visit(x);return;
            }
            for(int v=1;v<p;v++){
                x[idx[free[a]]]=v;
                loop(loop,a+1);
            }
        };
        loop(loop,0);
    }
};
vector<int> possible[2][2][1<<6];
void prepare(){
    low=(1<<m)-1;all=(1<<n)-1;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        H[i][j]=-8*B[i][j];
        for(int b=0;b<n;b++)H[i][j]+=B[i][b]*B[b][j];
    }
    for(int p:{5,7})for(int code:{1,5}){
        auto &L=possible[p==7][code==5];
        for(auto& a:L)a.clear();
        System g{};
        for(int R=1<<m;R<=all;R++)
            if(g.setup(p,code,R,0))L[R&low].push_back(R);
    }
}
void inspect(int p,int code,int R,bool zero_q){
    int q=35/p;
    if(!extend(q,8,E&~R))return;
    if(code==1&&(!zero_q||!extend(q,0,E&~R)))return;
    System g{};
    if(!g.setup(p,code,R,low&~E))return;
    g.generate([&](const V& x){
        int common=3;
        for(int i=m;i<n;i++)if((A&R)>>i&1){
            int bits=0;
            for(int d:{2*q,-2*q,2*q*q,-2*q*q})
                if((d-x[i])%p==0)bits|=(d-ell[i])%3==0?1:2;
            common&=bits;
        }
        if(!common)return;
        int S=R;
        for(int i=0;i<n;i++)if(dot(B[i],x)%p)S|=1<<i;
        if(!extend(q,8,E&~S))return;
        bool c5=zero_q&&extend(q,0,E&~S);
        if(code==1&&!c5)return;
        number[{p,code,c5?5:1,lambda3,cost}]++;
    });
}
void test(){
    vectors++;
    if(!ext[0][0].test()||!ext[1][0].test())return;
    bool z[]={ext[0][1].test(),ext[1][1].test()};
    if(!z[0]&&!z[1])return;
    filtered++;
    for(int p:{5,7})for(int code:{1,5}){
        if(code==5?!z[p==7]:!z[p!=7])continue;
        auto& L=possible[p==7][code==5];
        int u=E&low;
        for(;;){
            for(int R:L[u])if(R&A)inspect(p,code,R,z[p!=7]);
            if(!u)break;
            u=(u-1)&E&low;
        }
    }
}
void fill_ell(int i){
    while(i<n&&!signs[i])ell[i++]=0;
    if(i==n){test();return;}
    for(int t:{1,-2,4,-5}){
        int c=w[i]*(t*t-1);
        if(cost+c>34)break;
        cost+=c;ell[i]=t*signs[i];fill_ell(i+1);cost-=c;
    }
}
void choose_signs(int i){
    if(i==n){
        if(A<=low)return;
        lambda3=-1;E=0;
        for(int j=0;j<n;j++){
            int a=dot(B[j],signs);
            if(signs[j]){
                int u=mod(-a*signs[j],3);
                if(lambda3>=0&&lambda3!=u)return;
                lambda3=u;
            }else if(a%3==0)E|=1<<j;
        }
        if(!E)return;
        subsets++;
        for(int p:{5,7})for(int a:{8,0})ext[p==7][a==0].setup(p,a,E);
        fill_ell(0);
        return;
    }
    signs[i]=0;choose_signs(i+1);
    bool more=A!=0;
    A|=1<<i;cost+=w[i];
    signs[i]=1;choose_signs(i+1);
    if(more){signs[i]=-1;choose_signs(i+1);}
    A^=1<<i;cost-=w[i];
}
int main(){
    while(cin>>m>>n){
        assert(m<=6&&n>m&&n<N);
        matrices++;
        for(int j=0;j<n;j++)cin>>w[j];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>B[i][j];
        assert(cin);
        prepare();
        A=cost=0;choose_signs(0);
    }
    cout<<"matrices signed_sets vectors spectra\n"
        <<matrices<<" "<<subsets<<" "<<vectors<<" "<<filtered<<"\n";
    cout<<"p m_p max_m_q lambda3 cost count\n";
    for(auto [key,total]:number){
        auto [p,c,d,L,t]=key;
        cout<<p<<" "<<c<<" "<<d<<" "<<L<<" "<<t<<" "<<total<<"\n";
    }
}
