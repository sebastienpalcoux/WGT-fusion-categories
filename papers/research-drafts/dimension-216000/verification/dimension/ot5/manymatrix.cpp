// Explore signed degrees with n=9, a fixed high, full-level compression.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <fstream>
#include <string>
#include <vector>
#include <map>
using namespace std;
using Z=long long;
constexpr int N=9;
using Row=array<int,N>;
struct Table{
    Row m{},r{};
    int n;
    vector<Row> list[7];
    void gen(int weight,int j,int S,int Q){
        if(j==n){if(!S && !Q)list[weight].push_back(r);return;}
        for(int a=-7;a<=7;a++){
            if(weight*a%m[j])continue;
            int c=(6*weight/m[j])*a*a;
            if(c>Q)continue;
            r[j]=a;gen(weight,j+1,S-a,Q-c);
        }
    }
    void init(Row v,int dim){
        m=v;n=dim;
        for(int i=0;i<n;i++)
            if(find(m.begin(),m.begin()+i,m[i])==m.begin()+i)
                gen(m[i],0,3,54);
    }
};
map<Row,Table> tables;
int part[4]={1,2,3,6};
Z counts[4]={};
bool principal,oriented;
struct Search{
    int a[N],h,n,L,sig,y[N],ord[N+1];
    Row m,D[N];
    vector<Row> rows[N];
    void leaf(){
        ++counts[3];
        if(principal){
            cout<<h;for(int u:y)cout<<" "<<u;
            cout<<"\n";return;
        }
        cout<<n<<" "<<1<<" "<<0<<" "<<sig;
        for(int i=0;i<n;i++) cout<<" "<<m[i]<<" "<<a[i];
        cout<<" "<<1<<" "<<h;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)cout<<" "<<m[j]-3*D[i][j];
        for(int i=0;i<n;i++)cout<<" "<<2;
        cout<<"\n";
    }
    void join(int t){
        if(t>=n){leaf();return;}
        int i=ord[t];
        for(auto &r:rows[i]){
            bool ok=true;
            for(int j=0;j<t;j++){
                int u=ord[j];
                if(m[i]*r[u]!=m[u]*D[u][i]){ok=false;break;}
                int z=0;for(int b=0;b<n;b++)z+=6/m[b]*r[b]*D[u][b];
                if(z){ok=false;break;}
            }
            if(!ok)continue;
            bool canonical=true;
            for(int j=t+1;j<n && canonical;j++)for(int b=j+1;b<n;b++){
                int u=ord[j],v=ord[b];
                if(a[u]!=a[v] || m[u]!=m[v] || r[u]<=r[v])continue;
                bool same=true;
                for(int k=0;k<t;k++)if(D[ord[k]][u]!=D[ord[k]][v])same=false;
                if(same){canonical=false;break;}
            }
            if(!canonical)continue;
            D[i]=r;join(t+1);
        }
    }
    void solve(){
        assert(n<=N);++counts[1];
        for(int i=0;i<n;i++){ord[i]=i;rows[i].clear();}
        for(int i=n;i<N;i++)m[i]=0;
        Table &table=tables[m];
        if(table.list[1].empty())table.init(m,n);
        for(int w:part)for(auto &r:table.list[w]){
            int v=L-inner_product(a,a+n,r.begin(),0);
            if(v%27)continue;
            v/=27;
            for(int i=0;i<n;i++)if(m[i]==w && v%a[i]==0 && (!oriented || (9*v-sig*a[i])%35==0))rows[i].push_back(r);
        }
        for(int i=0;i<n;i++)if(rows[i].empty())return;
        ++counts[2];
        stable_sort(ord,ord+n,[&](int i,int j){return rows[i].size()<rows[j].size();});
        join(0);
    }
    void groups(int i,int j,int last){
        if(i==9){n=j;if(n>6)solve();return;}
        for(int w:part){
            if(i+w>9 || y[i]!=y[i+w-1])break;
            if(i>0 && y[i]==y[i-1] && w<last)continue;
            m[j]=w;a[j]=y[i];groups(i+w,j+1,w);
        }
    }
    void run(){
        while(cin>>y[0]){
            for(int i=1;i<9;i++)cin>>y[i];
            cin>>h;assert(cin);
            ++counts[0];
            L=accumulate(y,y+9,0)/3+3*h;
            if(!oriented){sig=0;groups(0,0,0);continue;}
            for(sig=-1;sig<=1;sig+=2)if((3*L-9*h-9*sig*h)%35==0)groups(0,0,0);
        }
        cerr<<"Seven or more low orbits, matrices "<<counts[3]<<"\n";
        
    }
};
int main(int argc,char **argv){
    assert(argc==2);string mode=argv[1];
    principal=mode=="principal";oriented=mode=="oriented";
    assert(principal || oriented || mode=="both");
    Search S{};S.run();
    assert(counts[0]==(principal?40394:(oriented?5516:123)));
    assert(counts[3]==(principal?620:(oriented?140:0)));
}
