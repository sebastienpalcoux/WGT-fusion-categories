// Secondary F test in reflected coordinates. The graph reader, row
// enumerator, Schur elimination and modular solver are those of orbit.cpp.
#ifdef NDEBUG
#error "Assertions must remain enabled"
#endif
#define main ordinary_entrypoint
#include "orbit.cpp"
#undef main
namespace fast {
using namespace complete;
namespace modsys=degrees;
using Vec=vector<LL>;
using Solver=vector<modsys::Col>;
using Specs=array<Vec,N>;
static Vec moduli,constant;
static Specs degrees_base;
static Solver fixed_terms;
static vector<Vec> bank;
static Vec dF[20];
static vector<int> current;
static LL inspected=0,kept=0,skips=0,completed=0,used=0,visits_sum=0,fits=0;
static LL maxcalls=5000, maxfits=1000;
static int detailed=0;
static bool possible=false;

// Signs in the reflected degree coordinates, including a sign change
// on each nonbase term. On the vacuum the degree is one.
int signD(int u,int h,int ell){
    assert(u%3&&ell%3);
    return ((u-A*ell)%3 ? -h*u : h*u);
}
void build(){
    using modsys::pos;
    moduli.assign(n,243);
    constant.assign(n,0);
    fixed_terms.clear();
    degrees_base[0]={1};
    for(int j=1;j<n;j++){
        auto& v=degrees_base[j];v.clear();
        if(a[j]){
            for(int u:{8,16,32,64}){
                int x=signD(u,3,k[j]);
                if((x/12-a[j])%5==0)v.push_back(x);
            }
            assert(v.size()==1);
        }else{
            for(int u:{5,25,125})if(u!=5||m[j]%4==0)
                v.push_back(signD(u,3,k[j]));
        }
        long long g=0;
        for(auto x:v)g=gcd(g,x);
        moduli[j]=81*m[j]*g;assert(moduli[j]<(1LL<<30));
    }
    // B is the stored shifted reflected compression, so add 9I.
    for(int j=0;j<n;j++){
        Vec col(n);
        for(int i=0;i<n;i++)
            col[i]=pos(m[i]*(B[i][j]+9*(i==j)),moduli[i]);
        auto const& v=degrees_base[j];
        if(v.size()==1){
            for(int i=0;i<n;i++)
                constant[i]=pos(constant[i]-v[0]*col[i],moduli[i]);
        }else fixed_terms.push_back({int(v.size()),col,v});
    }
    for(int ell=1;ell<=18;ell++)if(ell%9){
        int h=ell%3?1:3;
        auto& v=dF[ell];v.clear();
        for(int b=2;b<=64;b*=2)for(int w:{5,25,125})if(b*w!=8000||ell==h)
            v.push_back(signD(b*w,h,ell/h));
        sort(v.begin(),v.end());
    }
    bank.clear();
    for(auto const& r:atoms){
        Vec col(n);assert(r.c[0]>0&&r.c[0]<=18&&r.c[0]%9);
        for(int i=0;i<n;i++)col[i]=pos(r.m*r.c[i],moduli[i]);
        bank.push_back(move(col));
    }
}
bool fit(){
    using modsys::pos;
    if(++fits>maxfits){stopped=true;return true;}
    ++completed;
    auto& cols=modsys::C;
    cols=fixed_terms;
    modsys::r=n;modsys::mod=moduli;
    modsys::target=constant;
    // Every occurrence here represents an independently split row of the
    // least multiplicity. Group equal columns and their exact finite sums.
    map<Vec,Vec> groups;
    for(int idx:current){
        const auto& col=bank[idx];
        auto& v=groups[col];
        const auto& w=dF[atoms[idx].c[0]];
        if(v.empty())v=w;
        else{
            if(v.size()*w.size()>100000){stopped=true;return true;}
            Vec vv;vv.reserve(w.size()*v.size());
            for(auto x:v)for(auto y:w)vv.push_back(x+y);
            sort(vv.begin(),vv.end());vv.erase(unique(vv.begin(),vv.end()),vv.end());
            if(max(-vv.front(),vv.back())>=(1<<20)){stopped=true;return true;}
            v.swap(vv);
        }
    }
    for(auto& [k,v]:groups)cols.push_back({int(v.size()),k,move(v)});
    modsys::m=int(cols.size());assert(modsys::m<=1000);
    bool can=modsys::solve();
    used+=modsys::steps;
    if(modsys::steps>modsys::cut)stopped=true;
    return can;
}

void spend(int idx,int sign){
    auto& b=atoms[idx];
    for(int i=0;i<n;i++)if(b.c[i])for(int j=i;j<n;j++)if(b.c[j])
        R[i][j]=R[j][i]=R[i][j]+sign*b.m*b.c[i]*b.c[j];
}
bool recurse(const vector<int>& allowed){
    if(++calls>maxcalls){stopped=true;return true;}
    if(!R[0][0]){
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)if(R[i][j])return false;
        return fit();
    }
    vector<int> good;
    int count[N]={},g[N]={};
    for(int t:allowed)if(t>=0){
        const auto& b=atoms[t];
        bool ok=true;
        for(int j=0;j<n;j++)if(b.m*b.c[j]*b.c[j]>R[j][j]){ok=false;break;}
        if(!ok)continue;
        good.push_back(t);
        for(int j=0;j<n;j++)if(b.c[j]){
            count[j]++;g[j]=gcd(g[j],b.m*b.c[j]*b.c[j]);
        }
    }
    int h=-1;
    for(int j=0;j<n;j++)if(R[j][j]){
        if(!g[j]||R[j][j]%g[j])return false;
        if(h<0||count[j]<count[h]||
          (count[j]==count[h]&&R[j][j]/g[j]<R[h][h]/g[h]))h=j;
    }
    assert(h>=0);
    for(int& t:good){
        const auto& b=atoms[t];
        if(!b.c[h])continue;
        spend(t,-1);
        bool ok=true;
        for(int i=0;i<n&&ok;i++)for(int j=i+1;j<n;j++)
            if(LL(R[i][j])*R[i][j]>LL(R[i][i])*R[j][j]){ok=false;break;}
        if(ok&&reduced()){
            if(stopped)return true;
            current.push_back(t);
            if(recurse(good))return true;
            current.pop_back();
        }
        spend(t,1);
        t=-1;
    }
    return false;
}
bool check(){
    // F does not use the signed degree of any Y position yet.
    negativeA=false;
    atoms.clear();stopped=false;visits=calls=fits=0;
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){
        int x=324*m[i]*(i==j);
        for(int h=0;h<n;h++)x-=m[i]*B[i][h]*B[h][j];
        R[i][j]=R[j][i]=x;
        if(i==j&&x<0)return false;
    }
    assert(R[0][0]<=324);
    iota(order,order+n,0);
    stable_sort(order+1,order+n,[](int x,int y){
        return R[x][x]*m[y]*m[y]<R[y][y]*m[x]*m[x];
    });
    if(!reduced())return false;
    if(!stopped)choose(0,1,1,0,0);
    if(stopped)return true;
    current.clear();
    build();
    vector<int> good(atoms.size());
    iota(good.begin(),good.end(),0);
    vector<int> cost;
    for(auto& r:atoms)cost.push_back(inner_product(r.c.begin(),r.c.end(),r.c.begin(),0));
    stable_sort(good.begin(),good.end(),[&](int i,int j){
       if(cost[i]!=cost[j])return cost[i]>cost[j];
       if(atoms[i].m!=atoms[j].m)return atoms[i].m<atoms[j].m;
       return atoms[i].c<atoms[j].c;
    });
    return recurse(good);
}
void progress(){
    cerr<<"records "<<inspected<<" retained "<<kept<<" cutoffs "<<skips<<" fits "<<completed
        <<" steps "<<used<<" recursion "<<visits_sum<<endl;
}
int start(){
    ios::sync_with_stdio(false);
    string line;
    while(getline(cin,line)){
        istringstream inp(line);
        inp>>A>>n;n++;
        assert(inp&&n>1&&n<=36&&-8<=A&&A<=26);
        m[0]=1;a[0]=k[0]=eps[0]=0;B[0][0]=A-9;
        for(int i=1;i<n;i++){
            inp>>a[i]>>k[i]>>m[i];
            assert(inp&&abs(a[i])<=2&&0<k[i]&&k[i]<=5&&0<m[i]&&m[i]<=35);
            eps[i]=sign3(m[i]*A*k[i]);
            B[0][i]=3*k[i]*m[i];B[i][0]=3*k[i];
        }
        for(int i=1;i<n;i++)for(int j=i;j<n;j++){
            int x;inp>>x;
            assert(inp&&abs(x)<=3&&x*m[i]%m[j]==0);
            B[i][j]=9*x;B[j][i]=9*(x*m[i]/m[j]);
            assert(abs(B[j][i])<=27);
        }
        string extra;assert(!(inp>>extra));
        bool retained=check();
        if(stopped)assert(retained);
        if(detailed)cerr<<inspected<<' '<<retained<<' '<<stopped<<' '<<atoms.size()<<' '<<fits<<' '<<calls<<endl;
        if(retained){cout<<line<<'\n';kept++;}
        skips+=stopped;visits_sum+=calls;
        if(++inspected%5000==0)progress();
    }
    progress();return cin.bad()||!cout?1:0;
}
}
int main(int argc,char**argv){
    if(argc>1)fast::maxcalls=atoll(argv[1]);
    if(argc>2)fast::maxfits=atoll(argv[2]);
    if(argc>3)fast::detailed=atoi(argv[3]);
    return fast::start();
}
