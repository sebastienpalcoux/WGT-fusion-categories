// Neutral fifth-block ratios at a ternary block containing a critical 36.
// The driver twelve-targets.py supplies all three input files.
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
constexpr int N=16;
using row = array<int,N>;
using matrix = array<row,N>;

int inv(int x) {
    constexpr int v[]={0,1,3,2,4};
    assert(x%5);
    return v[(x%5+5)%5];
}
int mod(int x) { return (x%5+5)%5; }
int dy(int x) { assert(x); return x&-x; }
struct profile {
    int id,n;
    // Order of columns U,A,C, with C omitted for n=2.
    int p[3],q[3],w[3];
};
const profile cases[]={
    { 1,2,{3,3},{0,4},{3,4}},
    { 2,2,{3,3},{3,2},{3,1}},
    { 3,3,{0,2,0},{3,3,2},{0,2,0}},
    { 4,2,{0,2},{0,1},{0,1}},
    { 5,3,{4,3,0},{3,3,1},{4,3,0}},
    { 6,3,{3,4,0},{3,3,4},{3,4,0}},
    { 7,2,{2,0},{3,3},{2,0}},
    { 8,2,{0,2},{3,3},{0,2}},
    { 9,2,{4,3},{3,3},{4,3}},
    {10,2,{3,4},{3,3},{3,4}}
};
long long hits[11][2][2]={}, masks[2]={}, pairsizes[11][4]={};

struct block {
    // D records the signed degrees divided by three (mixed) or nine (full).
    // r is the number of low orbits in the mixed input. In either input
    // the indices i>=r with a_i=4 have degree 36.
    int r,n,g;
    bool full;
    row a,m,D,q,label;
    matrix M;
    vector<pair<int,row>> active;
    profile t;

    int value(const row &v,const row &x) const {
        int z=0;
        for(int i=0;i<n;i++)z+=v[i]*x[i];
        return z;
    }
    row apply(const row &x) const {
        row y{};
        for(int i=0;i<n;i++)y[i]=value(M[i],x);
        return y;
    }
    bool wanted(int i) const {
        return i>=r && a[i]==4 &&
               (label[i]==1 || ((t.id<=2 || t.id>=5) && label[i]==0));
    }

    // Mark tests for rows 2,5,6,9,10 of the table.
    void marks(int i,row &x,bool has) {
        if(i<n){
            x[i]=0;
            marks(i+1,x,has);
            if(a[i]%5){
                if(a[i]!=4 && !(a[i]==-8 && label[i]==1))return;
            } else if(dy(a[i])>4)return;
            x[i]=a[i];
            marks(i+1,x,has || wanted(i));
            x[i]=0;
            return;
        }
        if(!has)return;
        row y=apply(x);
        int h=-1;
        for(int j=0;j<n;j++){
            int u=dy(a[j]);
            if(y[j]%u)return;
            if(!x[j])continue;
            int bit=(y[j]/u)&1;
            if(h!=-1 && h!=bit)return;
            h=bit;
        }
        for(const auto &c:active)if(value(c.second,x)%dy(c.first))return;
        if(t.id!=2){
            row u{};
            bool hasA36=false;
            for(int j=0;j<n;j++)if(x[j]){
                assert(label[j]==0 || label[j]==1);
                if(label[j]==1 && a[j]==4)hasA36=true;
                u[j]=label[j]==1 ? x[j] : -x[j];
            }
            row z=apply(u);
            bool plus=true,minus=true;
            for(int j=0;j<n;j++){
                if(z[j]!=3*u[j])plus=false;
                if(z[j]!=-3*u[j])minus=false;
            }
            assert(plus || minus);
            if(!hasA36){pairsizes[t.id][3]++;return;}
            int count[2]={}, first=-1, c=0;
            for(int j=0;j<n;j++)if(x[j]){
                assert(a[j]==4 && (label[j]==0 || label[j]==1));
                count[label[j]]+=m[j];
                if(first<0){first=j;c=y[j]/4;}
                assert(y[j]==4*c);
                for(int k=0;k<n;k++)if(!x[k])assert(M[j][k]==M[first][k]);
            }
            bool extra=false;
            for(int j=0;j<n;j++)if(a[j]%5 && label[j]<0)extra=true;
            assert(extra);
            assert(c==1 || c==-1);
            assert(count[0]==count[1]);
            int r=count[0];
            assert(r==1 || r==2 || r==4);
            pairsizes[t.id][r==1?0:(r==2?1:2)]++;
            return;
        }
        int s=0;
        for(int j=0;j<n;j++)if(x[j]){
            assert(label[j]>=0);
            assert(a[j]==4 || a[j]==-8);
            assert(y[j]==3*x[j] || y[j]==-3*x[j]);
            s=y[j]/x[j];
        }
        for(int j=0;j<n;j++)assert(y[j]==s*x[j]);
        bool criticalA=false;
        for(int j=0;j<n;j++)if(x[j] && a[j]==4 && label[j]==1)criticalA=true;
        masks[criticalA]++;
        if(!criticalA)return;
        int first=-1,z=0;
        for(int j=0;j<n;j++)if(x[j]){
            assert(a[j]==4);
            z+=m[j];
            if(first<0)first=j;
            for(int k=0;k<n;k++)if(x[k])assert(M[j][k]==M[first][k]);
        }
        assert(z==3 || z==6);
        if(z==6)for(int j=0;j<n;j++)if(x[j])assert(m[j]==2);
    }

    void check() {
        // (M D_I)_j/D_j times g/e equals p_j at I=U
        // and w_I at j in U.  e=81 or 9, each its own inverse modulo 5.
        for(int j=0;j<t.n;j++){
            row x{};
            for(int i=0;i<n;i++)if(label[i]==j)x[i]=D[i];
            row y=apply(x);
            int got[3]={-1,-1,-1};
            for(int i=0;i<n;i++){
                if(!mod(D[i])){ if(mod(y[i]))return; continue; }
                if(label[i]<0)continue;
                int l=label[i],z=mod(y[i]*g*inv(D[i])*(full?4:1));
                if(!j && z!=t.p[l])return;
                if(!l && z!=t.w[j])return;
                if(t.id!=2 && t.id!=7 && got[l]!=-1 && got[l]!=z)return;
                got[l]=z;
            }
        }
        bool found[2]={};
        for(int j=r;j<n;j++)if(wanted(j)){
            found[label[j]]=true;
            if(t.id==1){
                int z=value(M[j],D);
                assert(z%4==0 && mod2(z/4)==label[j]);
            }
        }
        for(int j=0;j<2;j++)if(found[j])hits[t.id][full][j]++;
        if(t.id>=3){
            assert(t.q[0]);
            for(int j=0;j<n;j++)assert(!q[j] || q[j]==t.q[0]);
        }
        if(t.id==2 || t.id==5 || t.id==6 || t.id==9 || t.id==10){
            assert(full);
            row x{};
            marks(0,x,false);
        }
    }

    static int mod2(int z){return (z%2+2)%2;}
    void labels(int i,bool ok) {
        if(i==n){ if(ok)check(); return; }
        if(!q[i]){label[i]=-1; labels(i+1,ok);}
        if(!mod(D[i]))return;
        for(int j=0;j<t.n;j++)if(q[i]==t.q[j]){
            if(!j && a[i]%32==0)continue; // no degree with dyadic defect zero in U
            label[i]=j;
            labels(i+1,ok || wanted(i));
        }
    }

    void test() {
        row v=apply(D);
        for(int i=0;i<n;i++)if(!mod(D[i]) && mod(v[i]))return;
        for(auto ss:cases){
            t=ss;
            for(g=1;g<5;g++){
                bool ok=false,has=false;
                for(int i=0;i<n;i++){
                    q[i]=mod(v[i])?mod(mod(v[i])*inv(g*D[i])):0;
                    if(q[i]==t.q[1])has=true;
                    if(i>=r && a[i]==4 &&
                       (q[i]==t.q[1] || ((t.id<=2 || t.id>=5) && q[i]==t.q[0])))ok=true;
                }
                // With a target in U, either q_A=q_U or w_A is nonzero.
                if(ok && has)labels(0,false);
            }
        }
    }

    void read_mixed(istream &f) {
        full=false;
        int c,w,s;
        f>>r>>c>>w>>s; n=r+c;
        assert(n>=1 && n+w<=N);
        for(int i=0;i<n+w;i++)f>>m[i]>>a[i];
        assert(f);
        for(int j=n;j<n+w;j++)if(a[j]%5)return;
        for(int i=0;i<r;i++)for(int j=0;j<r;j++)f>>M[i][j];
        for(int i=r;i<n;i++)for(int j=0;j<r;j++){
            int z; f>>z;
            assert(3*m[j]*z%2==0 && 3*m[i]*z%2==0);
            M[i][j]=3*m[j]*z/2;
            M[j][i]=3*m[i]*z/2;
        }
        assert(f);
        for(int i=0;i<n;i++)D[i]=a[i]*(i<r?1:3);
        test();
    }

    void read_full(istream &f) {
        full=true;
        r=0;
        f>>n;assert(n>=1 && n<=N);
        for(int i=0;i<n;i++)f>>m[i];
        for(int i=0;i<n;i++)f>>a[i];
        D=a;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)f>>M[i][j];
        int k; f>>k; assert(f && k>=0);
        for(int j=0;j<k;j++){
            int v; row u{};
            f>>v;
            for(int i=0;i<n;i++)f>>u[i];
            active.push_back({v,u});
        }
        assert(f);
        test();
    }
};

int main() {
    int k=0;
    const int expected[]={222572,5939,363};
    for(string file:{"few","many","hom"}){
        ifstream fp(file); assert(fp);
        int count=0; string line;
        while(getline(fp,line)){
            istringstream src(line);
            block B{};
            if(k==2)B.read_full(src);
            else B.read_mixed(src);
            count++;
        }
        assert(count==expected[k]);
        cout<<file<<" "<<count<<"\n";
        k++;
    }
    cout<<"row, mixed U,A and full U,A\n";
    for(auto t:cases){
        cout<<t.id;
        for(int j=0;j<2;j++)for(int l=0;l<2;l++)cout<<" "<<hits[t.id][j][l];
        cout<<"\n";
    }
    for(int i:{5,6,9,10})
        cout<<"marked sizes for "<<i<<": "<<pairsizes[i][0]<<" "<<pairsizes[i][1]<<" "<<pairsizes[i][2]<<" "<<pairsizes[i][3]<<"\n";
    cout<<"marked masks, without and with A of degree 36: "<<masks[0]<<" "<<masks[1]<<"\n";
}
