// Exact degree check for at most six neutral low orbits.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <fstream>
#include <string>
#include <vector>
#include <map>
using namespace std;
using Z=long long;
constexpr int R=6,H=6,MAXM=9800;
using Mat=array<int,R*R>;
struct Data{
    vector<int> low,high,bucket[27];
    int islow[2*MAXM+1]={};
    unsigned allowed[2]={};
    unsigned divisors[10000]={};
    Data(){
        for(int x=2;x<=MAXM;x++)if(MAXM%x==0){
            int y=x%3==1?x:-x;
            bool mixed=(x%2==0)+(x%5==0)+(x%7==0)>=2;
            if(mixed||x==4||x==8){
                unsigned mask=1U<<high.size();
                high.push_back(y);
                for(int i=0;i<2;i++)if(i||mixed)allowed[i]|=mask;
                for(int a=0;a<10000;a+=x)divisors[a]|=mask;
            }
            if(mixed&&x!=10&&x!=50){
                low.push_back(y);islow[MAXM+y]=1;
                bucket[(y%27+27)%27].push_back(y);
            }
        }
        assert(high.size()<=32&&low.size()==26);
    }
} D;
long long counters[12]={};
int mod(int a,int q){return (a%q+q)%q;}
int inverse(int a,int q){for(int i=1;i<q;i++)if(mod(i*a,q)==1)return i;assert(false);return 0;}
struct Search{
    int r,c,w,k,s[R],t[H],u[H][R],J[H][R],B[H][R];
    int a[R],h[H],piv,order[R],chooser,ic[H],lhs[R],iorder[R],full;
    unsigned candidates[H];
    vector<Mat> F;
    const Mat *current;
    int lastinv;
    void leaf(){
        ++counters[5];
        cout<<r<<" "<<c<<" "<<w<<" "<<piv;
        for(int i=0;i<r;i++)cout<<" "<<s[i]<<" "<<a[i];
        for(int j=0;j<k;j++)cout<<" "<<t[j]<<" "<<h[j];
        for(int i=0;i<r*r;i++)cout<<" "<<(*current)[i];
        for(int j=0;j<k;j++)for(int i=0;i<r;i++)cout<<" "<<u[j][i];
        cout<<"\n";
    }
    // lhs initially equals F a / 9. B is the weighted matrix u_j(i)e_j.
    void assign_h(int n){
        int j=ic[n];
        for(unsigned m=candidates[j];m;m&=m-1){
            int v=h[j]=D.high[__builtin_ctz(m)];
            if(n==k-1){
                ++counters[4];
                bool good=true;
                for(int p=0;p<r;p++){
                    int i=iorder[p];
                    if((lhs[i]+B[j][i]*v)%(9*a[i])){good=false;break;}
                }
                if(good)leaf();
            }else{
                for(int i=0;i<r;i++)lhs[i]+=B[j][i]*v;
                assign_h(n+1);
                for(int i=0;i<r;i++)lhs[i]-=B[j][i]*v;
            }
        }
    }
    // J is the matrix u_j(i)s_i. Its product with a controls the h_j.
    void assigned_a(){
        ++counters[1];
        for(int j=k-1;j>=0;j--){
            int q=inner_product(J[j],J[j]+r,a,0);
            if(j>=c ? q!=0 : q%27!=0)return;
            int y=abs(q/27);assert(y<10000);
            candidates[j]=D.divisors[y]&D.allowed[u[j][piv]==-4];
            if(!candidates[j])return;
        }
        ++counters[2];
        int sz=1;
        for(int j=0;j<k;j++){
            int n=__builtin_popcount(candidates[j]);
            int i=j;
            while(i&&__builtin_popcount(candidates[ic[i-1]])>n){ic[i]=ic[i-1];--i;}
            ic[i]=j;
            sz*=n;
        }
        counters[6]=max(counters[6],Z(sz));counters[7]+=sz;
        for(int j=0;j<r;j++){
            int i=j;
            while(i&&abs(a[iorder[i-1]])<abs(a[j])){iorder[i]=iorder[i-1];--i;}
            iorder[i]=j;
        }
        for(auto &f:F){
            bool good=true;
            for(int i=0;i<r;i++){
                int v=inner_product(a,a+r,f.begin()+r*i,0);
                if(v%9){good=false;break;}
                lhs[i]=v/9;
            }
            if(!good)continue;
            ++counters[3];
            current=&f;assign_h(0);
        }
    }
    void assign_a(int n,int sum){
        int i=order[n],b=J[chooser][i];
        if(n==r-1){
            ++counters[0];
            if(w){
                if(sum%b)return;
                int v=-sum/b;
                if(abs(v)>MAXM||!D.islow[MAXM+v])return;
                a[i]=v;assigned_a();
            }else{
                for(int v:D.bucket[mod(-lastinv*sum,27)]){
                    a[i]=v;assigned_a();
                }
            }
            return;
        }
        for(int v:D.low){a[i]=v;assign_a(n+1,sum+b*v);}
    }
    void run(const vector<int>& desc,const vector<Mat>& forms){
        F=forms;
        int p=0;
        r=desc[p++];c=desc[p++];w=desc[p++];k=c+w;
        assert(2<=r&&r<=R&&c>=1&&k<=H);
        for(int i=0;i<r;i++)s[i]=desc[p++];
        for(int j=0;j<k;j++)t[j]=desc[p++];
        for(int j=0;j<k;j++)for(int i=0;i<r;i++){
            u[j][i]=desc[p++];
            assert(!(u[j][i]*s[i]%2)&&!(u[j][i]*t[j]%2));
            J[j][i]=u[j][i]*s[i]/2;B[j][i]=u[j][i]*t[j]/2;
        }
        for(piv=0;piv<r;piv++) if(s[piv]==1){
            int n=1,last=-1;
            chooser=w?c:0;
            assert(u[chooser][piv]==2||u[chooser][piv]==-4);
            for(int i=0;i<r;i++)if(i!=piv){
                if(w ? J[chooser][i]!=0 : J[chooser][i]%3!=0)last=n;
                order[n++]=i;
            }
            if(last<0){assert(w);continue;}
            swap(order[last],order[r-1]);
            if(!w)lastinv=inverse(J[0][order[r-1]],27);
            a[piv]=1;
            assign_a(1,J[chooser][piv]);
        }
    }
};
int main(){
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
        Search v{};
        v.run(g.first,g.second);
        ++s;
    }
    cerr<<"At most six low orbits, degree assignments "<<counters[5]<<"\n";
    assert(s==128 && counters[5]==185);
}
