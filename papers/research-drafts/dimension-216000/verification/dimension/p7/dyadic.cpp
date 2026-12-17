// Mixed neutral blocks, minimum zero, squared dyadic twist one.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <map>
#include <vector>
using namespace std;
using Z=int64_t;
constexpr int N=18, MM=1575, L=2*N+4;
using Row=array<int,N>;
using Mat=array<Row,N>;
using Degree=array<int,5>;   // signed x and positive h
using Top=array<int,3>;
const int F[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
struct Input{Degree d;Top y;};
struct Group{Top r;vector<Input> v;};
struct Eq{
    int kind; // 0 residual, 1+owner divisibility
    Row c{};
    int rhs,startMask=0;
};
struct Set{
    int count=0;
    int v[54]{};
    void add(int x){assert(count<54);v[count++]=x;}
};
#include "tables.h"
#include "dyadic.h"
struct Search{
    Dyadic dyad;
    int p,M,mode; // mode 0 fixed, 1 fixed high with moving minima, 2 two moving pairs
    string name;
    vector<int> odd;
    vector<Group> groups;
    int a,n,m,w[N]; // top, total, extra
    Mat Q0{},Q{},G{},B{},K{};
    int power[N];
    bool high[N],sat[N];
    Z count[15]{};
    int inverse[MM];
    int order[N],rank,pivot[N],freecol[N],nf[N+1],forced[N+1][N];
    Mat R{}; // reduction of Q-4I using the extra columns
    int residue[N];
    Set classes[N],domains[N][MM];
    vector<Eq> equations;
    vector<int> fresh[N],fixed;
    const Group *group=nullptr;
    Row y{},d{};
    int rhs[N],vrow[L+N],divisor[N+N];
    int priority[N],seq[N],nz[N];
    int chosen[N+1],assigned[N+1][N],ylen;
    bool topSat[4]{};
    map<vector<int>,Single> tables;
    Single *test[3]{};
    vector<int> T;
    bool covered[N]{};
    int countActive;
    int via[3][4]{};
    const Single::Bank *bank[3]{};
    int eta[3]{};
    const vector<Single::Extra> *opts[3]{};
    void merge(int j){
        if(j==a){post();return;}
        if(!covered[j]){merge(j+1);return;}
        for(auto&arr:*opts[j]){
            for(int i=1;i<test[j]->n;i++)y[via[j][i-1]]=arr[i-1];
            merge(j+1);
        }
    }
    void combine(int j){
        if(j==a){
            for(int i=0;i<4;i++){
                int val=K[i][4]*d[4];
                for(int k=0;k<a;k++)val+=G[i][k]*eta[k];
                if(val%divisor[n+i])return;
            }
            merge(0);return;
        }
        if(!covered[j]){
            int val=0;
            for(int k=0;k<n;k++)val+=Q[j][k]*y[k];
            eta[j]=val;combine(j+1);
        }else{
            for(const auto&pair:*bank[j]){
                eta[j]=pair.first;opts[j]=&pair.second;
                combine(j+1);
            }
        }
    }
    void single(){
        fill(covered,covered+n,false);
        countActive=m;
        for(int i=0;i<a;i++){
            test[i]=nullptr;
            if(mode)continue;
            int v=1<<i,b=0;
            while(v!=b){
                b=v;
                for(int j=0;j<n;j++)if(v>>j&1)for(int l=0;l<n;l++)if(Q[j][l])v|=1<<l;
            }
            if(__builtin_popcount(v&7)!=1)continue;
            vector<int> key={__builtin_popcount(v),M};
            for(int j=0;j<n;j++)if(v>>j&1)for(int l=0;l<n;l++)if(v>>l&1)key.push_back(Q[j][l]);
            auto it=tables.try_emplace(key,key,T,odd);
            test[i]=&it.first->second;
            int num=0;
            for(int j=0;j<n;j++)if(v>>j&1){
                covered[j]=true;
                if(j>=a){via[i][num++]=j;countActive--;}
            }
        }
    }
    void schedule(){
        for(int i=a;i<n;i++)priority[i]=0;
        for(int i=a;i<n;i++){
            int v=1<<i,b=0;
            while(v!=b){
                b=v;
                for(int j=0;j<n;j++)if(v>>j&1)for(int l=0;l<n;l++)if(Q[j][l])v|=1<<l;
            }
            priority[i]=1000*__builtin_popcount(v)+20*__builtin_ctz(v)+i;
        }
        int h=0;
        for(int i=a;i<n;i++)if(!covered[i])seq[h++]=i;
        sort(seq,seq+h,[&](int i,int j){return priority[i]<priority[j];});
    }
    ofstream out;
    int mod(int x){return (x%M+M)%M;}
    int vectorG(int i,int j){
        if(mode==0)return F[i][j];
        if(mode==1)return j==0?F[i][0]+F[i][1]:F[i][2];
        if(j==0)return i==0?2:i==3?-2:0;
        return i==1||i==2?2:0;
    }
    int contact(int j){return (mode==2&&(j==1||j==2))?0:4;}
    int orbit(int j){return j<4?1:j==4?(mode==2?2:1):w[a+j-5];}
    void inputs(){
        ifstream f(name+"-"+to_string(p)+".degrees");
        assert(f);
        Degree d;map<Top,vector<Input>> q;
        while(f>>d[0]){
            for(int i=1;i<=4;i++)f>>d[i];
            assert(f);
            Top t{},u{};
            for(int k=0;k<(mode==0?3:2);k++){
                int z=0;
                for(int j=0;j<4;j++)z+=vectorG(j,k)*d[j];
                int b=(mode==2|| (mode==1&&k==0))?4:2;
                assert(z%b==0);t[k]=z/b;u[k]=mod(t[k]);
            }
            q[u].push_back({d,t});
        }
        groups.clear();
        for(auto&e:q)groups.push_back({e.first,e.second});
    }
    bool load(ifstream& f){
        if(!(f>>a>>n))return false;
        assert(n<=N-4 && a==(mode==0?3:2));m=n-a;
        int top=0,tr=0;
        for(int i=0;i<n;i++)f>>w[i];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)f>>Q0[i][j];
        assert(f);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int z=(i==j?16:0);
            for(int k=0;k<n;k++)z-=Q0[i][k]*Q0[k][j];
            B[i][j]=z;
            if(i==j){tr+=z;if(i<a)top+=z;}
        }
        if((!tr&&mode==0)||top<2*(tr/16)){m=-1;return true;}
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            if(w[i]*B[i][j]%2){m=-1;return true;}
        assert(!(tr%16));
        for(int i=a;i<n;i++){
            int cost=0;
            for(int j=0;j<a;j++)cost+=w[i]*Q0[i][j]*Q0[i][j]*2/w[j];
            high[i]=(cost==32 &&
                     (a==3 ? *max_element(Q0[i].begin(),Q0[i].begin()+3)==4 :
                         (mode==2 ? abs(Q0[i][0])==4 :
                           abs(Q0[i][1])==4||(abs(Q0[i][0])==4&&Q0[i][1]==0))));
            power[i]=high[i]?4:2;
            sat[i]=!B[i][i];
            if(high[i])assert(sat[i]);
        }
        return true;
    }
    void reduce(){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)R[i][j]=covered[i]?0:mod(Q[i][j]-(i==j?4:0));
        rank=0;int nf0=0;
        for(int f=0;f<countActive;f++){
            int j=seq[f];
            int h=rank;
            while(h<n&&!inverse[R[h][j]])h++;
            if(h==n){freecol[nf0++]=j;continue;}
            swap(R[h],R[rank]);
            int b=inverse[R[rank][j]];
            for(int k=0;k<n;k++)R[rank][k]=b*R[rank][k]%M;
            for(int i=0;i<n;i++)if(i!=rank&&R[i][j]){
                int u=M-R[i][j];
                for(int k=0;k<n;k++)R[i][k]=(R[i][k]+u*R[rank][k])%M;
            }
            pivot[rank++]=j;
        }
        fill(nf,nf+n+1,0);
        for(int i=0;i<n;i++){
            int h=0;
            for(int k=0;k<nf0;k++)if(R[i][freecol[k]])h=k+1;
            forced[h][nf[h]++]=i;
        }
    }
    void init(int sign){
        K={};
        int nh=orbit(4);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)Q[i][j]=sign*Q0[i][j];
        for(int i=0;i<4;i++){
            for(int j=0;j<a;j++)G[i][j]=vectorG(i,j);
            K[4][i]=contact(i);K[i][4]=nh*K[4][i];
        }
        for(int i=0;i<4;i++){
            for(int j=0;j<4;j++){
                int z=0;
                for(int k=0;k<a;k++)for(int l=0;l<a;l++)z+=G[i][k]*Q[k][l]*G[j][l]/w[l];
                assert(!(z%2));K[i][j]=z/2;
            }
            for(int j=a;j<n;j++){
                int b=5+j-a;
                for(int k=0;k<a;k++){
                    K[i][b]+=G[i][k]*Q[k][j];K[b][i]+=Q[j][k]*G[i][k]/w[k];
                }
            }
        }
        for(int i=a;i<n;i++)for(int j=a;j<n;j++)K[5+i-a][5+j-a]=2*Q[i][j];
        for(int i=a;i<n;i++){
            for(int k=0;k<classes[i].count;k++)domains[i][classes[i].v[k]].count=0;
            classes[i].count=0;
            for(int h:odd){
                if(!high[i]&&((h%3==0)+(h%5==0)+(h%7==0)<2))continue;
                for(int v:{-power[i]*h,power[i]*h}){
                    auto &d=domains[i][mod(v)];
                    if(!d.count)classes[i].add(mod(v));
                    d.add(v);
                }
            }
        }
        single();schedule();reduce();
        equations.clear();
        auto add=[&](Eq e){
            for(int i=a;i<n;i++)if(e.c[i]||e.kind==i+1)e.startMask|=1<<i;
            if(e.startMask||e.kind||any_of(e.c.begin(),e.c.begin()+a,[](int x){return x!=0;}))
                equations.push_back(e);
        };
        for(int j=0;j<n;j++)if(!covered[j])add(Eq{0,B[j]});
        for(int j=a;j<n;j++)if(!covered[j])add(Eq{j+1,Q[j]});
        if(mode)for(int j=0;j<4;j++){
            Eq e{};e.kind=n+j+1;
            for(int i=0;i<n;i++)for(int k=0;k<a;k++)e.c[i]+=G[j][k]*Q[k][i];
            add(e);
        }
        // Upper saturated coordinates satisfy (Qy)_i=16 b_i, with b_i odd.
        if(!mode)for(int i=0;i<a;i++)if(!covered[i]&&!B[i][i])add(Eq{n+4+i+1,Q[i]});
        for(int i=0;i<4;i++){
            bool same=true;
            for(int j=0;j<a;j++){
                int z=0;for(int h=0;h<a;h++)z+=G[i][h]*B[h][j];
                if(z)same=false;
            }
            topSat[i]=same;
        }
        ylen=0;
        for(int k=0;k<=countActive-rank;k++){
            chosen[k]=0;
            if(k)assigned[k][chosen[k]++]=freecol[k-1];
            for(int j=0;j<nf[k];j++)if(forced[k][j]<rank)assigned[k][chosen[k]++]=pivot[forced[k][j]];
            for(int j=0;j<chosen[k];j++)order[ylen++]=assigned[k][j];
        }
        assert(ylen==countActive);
        dyad.build(n,a,mode,Q,B,ylen,order,power,covered);
        fixed.clear();
        for(int i=a;i<n;i++)fresh[i].clear();
        for(int j=0;j<int(equations.size());j++){
            int last=-1;
            for(int k=0;k<countActive;k++)if(equations[j].startMask>>order[k]&1)last=order[k];
            if(last<0)fixed.push_back(j);else fresh[last].push_back(j);
        }
    }
    bool parity(const Input& input){
        if(mode==2)return true;
        int h=input.d[4];
        for(int i=0;i<8;i++){
            int b[3]={1+2*(i&1),1+(i&2),1+((i&4)>>1)};
            if(mode==0 && (h+b[0]+b[1]+b[2])%4)continue;
            if(mode==1 && (b[1]-h)%4)continue;
            bool ok=true;
            for(int j=0;j<a;j++){
                int z=input.y[j];
                for(int k=0;k<a;k++)z-=Q[j][k]*b[k];
                if(z%4)ok=false;
            }
            if(ok)return true;
        }
        return false;
    }
    void post(){
        ++count[6];
        for(int i=a;i<n;i++)d[5+i-a]=y[i];
        int size=m+5;
        int options[N],no=0,q[N];
        for(int j=0;j<size;j++){
            q[j]=(d[j]%(p*p)==0?p*p:d[j]%p==0?p:1);
            if(j==4)continue;
            if(p==3?q[j]==1:q[j]!=p*p&&(d[j]%4==0||d[j]%(105/p)==0))
                options[no++]=j;
        }
        for(int mask=0;mask<(1<<no);mask++){
            int idx[N]={4},nz=1;
            bool take[N]{};take[4]=true;
            for(int j=0;j<no;j++)if(mask>>j&1)take[idx[nz++]=options[j]]=true;
            if(mode&&take[1]!=take[2])continue;
            bool ok=true;
            int lambda=1;
            if(p==3){
                int v=0;for(int j=0;j<nz;j++)v+=K[4][idx[j]]*d[idx[j]];
                lambda=0;
                while((v-8*lambda*d[4])%3)++lambda;
            }
            for(int i=0;i<size;i++){
                int v=0;
                for(int j=0;j<nz;j++)v+=K[i][idx[j]]*d[idx[j]];
                if(v%q[i]||(take[i]&&(v-8*lambda*d[i])%(q[i]*p))){ok=false;break;}
            }
            if(!ok)continue;
            ++count[7];
            out<<nz;
            for(int j=0;j<nz;j++)out<<' '<<d[idx[j]];
            for(int j=0;j<nz;j++)out<<' '<<orbit(idx[j]);
            for(int i=0;i<nz;i++)for(int j=0;j<nz;j++)out<<' '<<K[idx[i]][idx[j]];
            out<<'\n';
        }
    }
    bool eq(int j,int z){
        int k=equations[j].kind-1;
        return k<0?z==0:k>=n+4?(z-16)%32==0:z%divisor[k]==0;
    }
    void assign(int k,int j,int depth){
        if(j==chosen[k]){
            if(k==countActive-rank){if(mode)post();else combine(0);return;}
            int i=freecol[k];
            auto &D=classes[i];
            for(int t=0;t<D.count;t++){
                residue[i]=D.v[t];solve(k+1,depth);
            }
            return;
        }
        int i=assigned[k][j];
        const auto& opts=domains[i][residue[i]];
        int len=int(fresh[i].size());
        int buf[L+N];
        for(int t=0;t<len;t++){
            int f=fresh[i][t];
            const auto&c=equations[f].c;
            int z=vrow[f];
            for(int u=0;u<depth;u++)z+=c[order[u]]*y[order[u]];
            buf[t]=z;
        }
        const int v0=dyad.value(i,depth,order,y);
        for(int z=0;z<opts.count;z++){
            if(!dyad.allowed(i,v0,opts.v[z]))continue;
            y[i]=opts.v[z];divisor[i]=(y[i]/power[i])*(sat[i]?32:1);
            bool ok=true;
            for(int t=0;t<len;t++){
                int f=fresh[i][t];
                if(!eq(f,buf[t]+equations[f].c[i]*y[i])){ok=false;break;}
            }
            if(ok)assign(k,j+1,depth+1);
        }
    }
    void solve(int k,int depth){
        for(int t=0;t<nf[k];t++){
            int i=forced[k][t];
            int v=rhs[i];
            for(int j=0;j<k;j++)v-=R[i][freecol[j]]*residue[freecol[j]];
            v=mod(v);
            if(i<rank){
                if(!domains[pivot[i]][v].count)return;
                residue[pivot[i]]=v;
            }else if(v)return;
        }
        ++count[5];
        assign(k,0,depth);
    }
    void loop(){
        for(const auto&g:groups){
            ++count[2];
            group=&g;
            for(int i=0;i<n;i++){
                int z=0;
                for(int j=0;j<a;j++)z-=R[i][j]*g.r[j];
                rhs[i]=z;
            }
            for(const auto&input:g.v){
                if(test[0]&&!(bank[0]=test[0]->reach(input.y[0])))continue;
                if(test[1]&&!(bank[1]=test[1]->reach(input.y[1])))continue;
                if(test[2]&&!(bank[2]=test[2]->reach(input.y[2])))continue;
                if(!parity(input)||!dyad.ready(input.y,input.d[4]))continue;
                for(int i=0;i<a;i++)y[i]=input.y[i];
                for(int i=0;i<4;i++)d[i]=input.d[i];
                d[4]=4*input.d[4];
                for(int i=0;i<4;i++)divisor[n+i]=d[i]*(topSat[i]?64:1);
                for(int j=0;j<int(equations.size());j++){
                    int o=equations[j].kind-n-1;
                    int z=(o>=0&&o<4)?K[o][4]*d[4]:0;
                    for(int k=0;k<a;k++)z+=equations[j].c[k]*y[k];
                    vrow[j]=z;
                }
                ++count[3];
                bool ok=true;
                for(int j:fixed)if(!eq(j,vrow[j])){ok=false;break;}
                if(!ok)continue;
                ++count[4];solve(0,0);
            }
        }
    }
    void run(int mode_,int prime){
        mode=mode_;name=mode==0?"fixed":mode==1?"fixedpair":"doublepair";
        p=prime;M=p==3?35:p==5?315:1575;
        for(int i=0;i<M;i++){
            inverse[i]=0;
            for(int j=1;j<M;j++)if(i*j%M==1){inverse[i]=j;break;}
        }
        ifstream f(mode==0?"fixed.mat":name+".mat");
        assert(f);
        ifstream g("extra.degrees");int h;odd.clear();while(g>>h)odd.push_back(h);
        assert(!odd.empty());
        inputs();
        for(auto&g:groups)for(auto&d:g.v)for(int t:d.y)T.push_back(t);
        sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());
        out.open("dyadic-"+name+"-"+to_string(p)+".covers");
        while(load(f)){
            ++count[0];
            
            if(m<0)continue;
            ++count[1];
            for(int s:{1,-1}){init(s);loop();}
            
        }
        out.close(); assert(out);
        cout<<name<<' '<<p;
        for(int i=0;i<8;i++)cout<<' '<<count[i];
        cout<<endl;
    }
};
int main(int argc,char**argv){
    assert(argc>=3);
    static Search test;
    test.run(atoi(argv[1]),atoi(argv[2]));
}
