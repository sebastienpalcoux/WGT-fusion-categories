// Third homogeneous shape at degree 72. All arithmetic on small signed
// integers, or over the prime fields. Each input record is one orbit matrix.
// Neutral low orbits come first, neutral high orbits last.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;

constexpr int N=16;
using V=array<int,N>;
using M=array<V,N>;
int id,m,n,low,high,all;
V w,ell,s;
M B;

int mod(int x,int p){int r=x%p;return r<0?r+p:r;}
int inverse(int x,int p){
    for(int y=1;y<p;y++)if((x*y)%p==1)return y;
    assert(false);return 0;
}
int dot(const V& a,const V& b){
    int x=0;for(int i=0;i<n;i++)x+=a[i]*b[i];return x;
}
bool has(int mask,int i){return (mask>>i)&1;}
long long matrices,subsets,vectors,filtered,partitions,spectra[4],contacts[2],dual[2];
int A,D,cost,lambda3;

// Test whether v agrees off mask with an eigenvector of B.
// Eliminate on the columns in mask, then apply the remaining rows to v.
struct Extension {
    M a{};
    int p=0,r=0;
    void setup(int prime,int eigen,int mask){
        p=prime;r=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            a[i][j]=mod(B[i][j]-eigen*(i==j),p);
        for(int j=0;j<n;j++)if(has(mask,j)){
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
    bool test(const V& v) const{
        for(int i=r;i<n;i++)if(dot(a[i],v)%p)return false;
        return true;
    }
};
map<tuple<int,int,int>,Extension> tests;
const Extension& ext(int p,int eigen,int mask){
    auto& a=tests[{p,eigen,mask}];
    if(!a.p)a.setup(p,eigen,mask);
    return a;
}
const Extension *full[2][2];

// Compute all x with support in mask and Bx = 8x.
// The support R is read from each nonzero solution.
struct Solutions {
    int p=0,s=0,rank=0;
    V idx{},lead{},free{};
    M rows{};
    void setup(int prime,int mask){
        p=prime;
        for(int i=0;i<n;i++)if(has(mask,i))idx[s++]=i;
        for(int i=0;i<n;i++)for(int j=0;j<s;j++)
            rows[i][j]=mod(B[i][idx[j]]-8*(i==idx[j]),p);
        for(int j=0;j<s;j++){
            int i=rank;while(i<n&&!rows[i][j])i++;
            if(i==n){free[j-rank]=j;continue;}
            swap(rows[rank],rows[i]);
            int t=inverse(rows[rank][j],p);
            for(int b=j;b<s;b++)rows[rank][b]=rows[rank][b]*t%p;
            for(i=0;i<n;i++)if(i!=rank&&rows[i][j]){
                int f=rows[i][j];
                for(int b=j;b<s;b++)rows[i][b]=mod(rows[i][b]-f*rows[rank][b],p);
            }
            lead[rank++]=j;
        }
    }
    template<class F> void generate(F visit)const{
        V x{};
        auto loop=[&](auto&&loop,int a)->void{
            if(a==s-rank){
                for(int i=0;i<rank;i++){
                    int v=0;
                    for(int j=0;j<s-rank;j++)v+=rows[i][free[j]]*x[idx[free[j]]];
                    x[idx[lead[i]]]=mod(-v,p);
                }
                int R=0;
                for(int i=0;i<n;i++)if(x[i])R|=1<<i;
                if(R)visit(R,x);
                return;
            }
            for(int v=0;v<p;v++){
                x[idx[free[a]]]=v;
                loop(loop,a+1);
            }
        };
        loop(loop,0);
    }
};
using Solution=pair<int,V>;
map<pair<int,int>,vector<Solution>> cache;

void inspect(int p,int Dp){
    int q=35/p;
    int mask=Dp|(high&~D);
    auto [it,fresh]=cache.try_emplace({p,mask});
    auto& list=it->second;
    if(fresh){
        Solutions g;
        g.setup(p,mask);
        g.generate([&](int R,const V& x){
            if((R&high)&&(m!=8||has(R,m)))list.emplace_back(R,x);
        });
    }
    for(auto& [R,x]:list){
        if(!(A&R))continue;
        // x is d_R in signed coordinates. Match the signed degrees.
        int common=3;
        for(int i=0;i<n;i++)if(has(R,i)){
            int options=0;
            for(int a:{q,-q,q*q,-q*q}){
                if(i>=m&&(4*a-x[i])%p==0)
                    options|=has(A,i)?((4*a-ell[i])%3==0?1:2):3;
                if(has(Dp,i)&&(6*a*(1+(i>=m))-x[i])%p==0)
                    options|=3;
            }
            common&=options;
        }
        if(!common)continue;
        contacts[p==7]++;
        // b = K3 d_P has prescribed values on the low part of R.
        int prescribed=R&low;
        int ok=0;
        for(int sign:{1,-1}){
            V v{};
            for(int i=0;i<n;i++)
                v[i]=has(prescribed,i)?3*x[i]:sign*ell[i];
            if(ext(p,8,Dp&~prescribed).test(v))ok|=sign==1?1:2;
        }
        if(!ok)continue;
        dual[p==7]++;
        cout<<id<<' '<<p<<' '<<A<<' '<<Dp<<' '<<(D^Dp)<<' '<<common<<' '<<ok;
        for(int i=0;i<n;i++)cout<<' '<<ell[i];
        for(int i=0;i<n;i++)cout<<' '<<x[i];
        cout<<'\n';
    }
}
void test(){
    vectors++;
    if(!full[0][0]->test(ell)||!full[1][0]->test(ell))return;
    bool n5=full[0][1]->test(ell),n7=full[1][1]->test(ell);
    if(!n5&&!n7)return;
    filtered++;
    int D5=D;
    for(;;){
        int D7=D^D5;
        partitions++;
        if(ext(5,8,D5).test(ell)&&ext(7,8,D7).test(ell)){
            int c=(n5&&ext(5,-4,D5).test(ell))+2*(n7&&ext(7,-4,D7).test(ell));
            spectra[c]++;
            if(c&1)inspect(7,D7);
            if(c&2)inspect(5,D5);
        }
        if(!D5)break;
        D5=(D5-1)&D;
    }
}
void fill_ell(int i){
    while(i<n&&!s[i])ell[i++]=0;
    if(i==n){test();return;}
    for(int t:{1,-2,4,-5}){
        int c=w[i]*(t*t-1);
        if(cost+c>34)break;
        cost+=c;ell[i]=t*s[i];fill_ell(i+1);cost-=c;
    }
}
void choose_signs(int i){
    if(i==n){
        if(!(A&high)||(m==8&&!has(A,m)))return;
        lambda3=-1;D=0;
        for(int j=0;j<n;j++){
            int a=dot(B[j],s);
            if(s[j]){
                int u=mod(-a*s[j],3);
                if(lambda3>=0&&lambda3!=u)return;
                lambda3=u;
            }else if(a%3==0)D|=1<<j;
        }
        if(!D)return;
        subsets++;
        for(int p:{5,7})for(int a:{8,-4})full[p==7][a<0]=&ext(p,a,D);
        fill_ell(0);
        return;
    }
    s[i]=0;choose_signs(i+1);
    bool more=A!=0;
    A|=1<<i;cost+=w[i];
    s[i]=1;choose_signs(i+1);
    if(more){s[i]=-1;choose_signs(i+1);}
    A^=1<<i;cost-=w[i];
}
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    while(cin>>id>>m>>n){
        assert(m<=8&&n>m&&n<N);
        matrices++;
        for(int j=0;j<n;j++)cin>>w[j];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>B[i][j];
        assert(cin);
        low=(1<<m)-1;all=(1<<n)-1;high=all^low;
        cache.clear();tests.clear();
        A=cost=0;choose_signs(0);
    }
    cerr<<"matrices signed_sets vectors spectra partitions\n"
        <<matrices<<" "<<subsets<<" "<<vectors<<" "<<filtered<<" "<<partitions<<"\n";
    cerr<<"extra_negative_at_5 at_7 both\n"
        <<spectra[1]<<" "<<spectra[2]<<" "<<spectra[3]<<"\n";
    cerr<<"p contacts dual\n";
    for(int p:{5,7})cerr<<p<<" "<<contacts[p==7]<<" "<<dual[p==7]<<"\n";
}
