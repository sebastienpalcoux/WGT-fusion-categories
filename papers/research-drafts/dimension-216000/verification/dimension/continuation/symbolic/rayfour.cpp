// Verifier for fam:rayfour. Compile with g++ -std=c++17 -O3 rayfour.cpp -o rayfour
// Run without arguments, assertions enabled. The compiler must support __uint128_t.
// This is the form and omission-set enumeration of all_dyadic.cpp with one
// unbounded prime t. Each representative u_i = x_i t^v with v>0 permits v
// to increase by a multiple of two, or of stepQ(t,q) when q is omitted.
// Layers tests the divisibility requirements over the entire infinite set.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <cstring>
#include <limits>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>
#include <cassert>
using namespace std;
int needed(int r,int H) {
    if(r<=2*H) return 1;
    for(int m=1;m<r;++m)
        if((r-1)%m==0 && (r-1)/m<=H) return m;
    abort();
}
vector<int> allowed;
int first_level=9;
int stepQ(int t,int q) {
    int h=2;
    int p=t*t%q;
    while(p!=1) h+=2,p=p*t*t%q;
    return h;
}

using Vec = array<int,16>;
using Mat = array<Vec,16>;
using Triple = array<int,3>;
using Count = uint64_t;
using List = vector<Vec>;
Triple primes;


struct Form {
    int n=0;
    Vec m{}, c{};
    Mat A{};
};

struct Counts {
    Count forms=0, combinations=0, reduced=0, solutions=0;
} counts[17];

int mod(int64_t x,int p) { return (x%p+p)%p; }

// Permutations fix the vacuum. With only_one set, stop after one match.
List isometries(const Form& F,const Form& G,bool only_one=false) {
    List result;
    if (F.n!=G.n) return result;
    Vec perm{};
    function<void(int,int)> extend=[&](int i,int taken) {
        if (i==F.n) { result.push_back(perm); return; }
        for (int j=0;j<F.n;++j) {
            if ((taken>>j)&1 || (i==0 && j!=0)) continue;
            if (F.m[i]!=G.m[j] || F.c[i]!=G.c[j] ||
                F.A[i][i]!=G.A[j][j]) continue;
            int k=0;
            while (k<i && F.A[i][k]==G.A[j][perm[k]]) ++k;
            if (k!=i) continue;
            perm[i]=j;
            extend(i+1,taken|(1<<j));
            if (only_one && !result.empty()) return;
        }
    };
    extend(0,0);
    return result;
}

void remember(vector<Form>& forms,const Form& F) {
    for (auto& G:forms) if (!isometries(F,G,true).empty()) return;
    forms.push_back(F);
}

// sizes is the sorted list of orbit lengths other than the vacuum.
void partitions(int left,int least,vector<int>& part,vector<vector<int>>& out) {
    if (!left) { out.push_back(part); return; }
    for (int a=least;a<=left;a*=2) {
        part.push_back(a);
        partitions(left-a,a,part,out);
        part.pop_back();
    }
}

// Symmetric integral orbit averages with A diag(m) A = 16 diag(m)^(-1).
vector<Form> small_forms(int odd,int high) {
    vector<Form> all;
    vector<int> part;
    vector<vector<int>> O,H;
    partitions(odd-1,1,part,O);
    partitions(high,1,part,H);
    for (auto& os:O) for (auto& hs:H) {
        Form F;
        F.n=1; F.m[0]=F.c[0]=1;
        for (int a:os) { F.c[F.n]=1; F.m[F.n++]=a; }
        for (int a:hs) { F.c[F.n]=2; F.m[F.n++]=a; }
        const int n=F.n;
        auto& A=F.A;
        auto& m=F.m;
        auto& c=F.c;
        // At most one exceptional vacuum entry 3, necessarily fixed.
        // By permutation it is the vacuum or the first fixed odd nonunit.
        const int first=(odd+4*high==16 ? -1 : 0);
        const int last=(first<0 ? -1 : (m[1]==1 && c[1]==1 ? 1 : 0));
        for (int D=first;D<=last;++D) {
            for (int j=0;j<n;++j)
                A[0][j]=A[j][0]=(j==D ? 3 : c[j]);
            function<void(int,int,int)> fill_row;
            function<void(int)> begin_row=[&](int i) {
                if (i==n) { remember(all,F); return; }
                int need=16/m[i];
                for (int j=0;j<i;++j) need-=m[j]*A[i][j]*A[i][j];
                fill_row(i,i,need);
            };
            fill_row=[&](int i,int j,int need) {
                if (need<0) return;
                if (j==n) {
                    if (need) return;
                    for (int h=0;h<i;++h) {
                        int scalar=0;
                        for (int k=0;k<n;++k) scalar+=m[k]*A[i][k]*A[h][k];
                        if (scalar) return;
                    }
                    begin_row(i+1);
                    return;
                }
                for (int a=-4;a<=4;++a) {
                    if (m[j]*a*a>need) continue;
                    if (c[i]*c[j]==4 && a) continue;
                    if (c[i]*c[j]==2 && a!=0 && a*a!=4) continue;
                    if (m[i]==1 || m[j]==1) {
                        if (c[i]*c[j]==1 && a%2==0) continue;
                        if (c[i]*c[j]==2 && !a) continue;
                    }
                    A[i][j]=A[j][i]=a;
                    fill_row(i,j+1,need-m[j]*a*a);
                }
            };
            begin_row(1);
        }
    }
    return all;
}

// Enumerate symmetric pairings on the group with cyclic orders e.
// All exponents are taken modulo L, the largest order.
vector<Form> group_forms(const vector<int>& e) {
    int L=e[0], r=int(e.size());
    vector<Form> all;
    Form F;
    vector<Vec> reps;
    set<Vec> seen;
    for (int code=0;code<16;++code) {
        Vec x{};
        int a=code;
        for (int i=0;i<r;++i) { x[i]=a%e[i]; a/=e[i]; }
        if (seen.count(x)) continue;
        int old=int(seen.size());
        reps.push_back(x);
        for (int k=1;k<L;k+=2) {
            Vec y{};
            for (int i=0;i<r;++i) y[i]=k*x[i]%e[i];
            seen.insert(y);
        }
        F.c[F.n]=1;
        F.m[F.n++]=int(seen.size())-old;
    }
    Mat C{};
    function<void(int,int)> generate=[&](int i,int j) {
        if (i==r) {
            for (int a=0;a<F.n;++a) {
                bool radical=true;
                for (int b=0;b<F.n;++b) {
                    int exponent=0;
                    for (int k=0;k<r;++k) for (int l=0;l<r;++l)
                        exponent+=C[k][l]*reps[a][k]*reps[b][l];
                    exponent%=L;
                    if (exponent) radical=false;
                    F.A[a][b]=(exponent==0)-(exponent==L/2);
                }
                if (a && radical) return;
            }
            remember(all,F);
            return;
        }
        for (int t=0;t<L;t+=L/min(e[i],e[j])) {
            C[i][j]=C[j][i]=t;
            if (j+1<r) generate(i,j+1);
            else generate(i+1,i+1);
        }
    };
    generate(0,0);
    return all;
}

// For an unassigned row i at layer k, res[i] is the exact sum from the
// assigned positions divided by t^k. The same sum modulo base is sum[i]
// at every row. R is t^k modulo base. live is the set of unassigned rows.
// The arithmetic bound for every row is sum_j |B_ij| <= 16.

struct Layers {
    int n=0,t=0,period=0,Tq=0,Tt=0,base=0;
    Mat B{};
    Vec step{},x{},md{};
    int all=0,cycle=0,mask[64]={};
    long long trials=0,nodes=0,passes=0;
    Vec chosen{};
    bool advanced=false;
    static constexpr int scale=19;
    Count epoch=0,skipped=0;
    Count stamp[1<<scale]{},entry[1<<scale]{};
    // At the first layer only the values of u on T_t and the residues of
    // u/t elsewhere matter. Encode the first by indices 1,...,12 and the
    // second directly. Position zero is fixed. The cache is keyed within
    // the given support triple, with exact comparison on every lookup.
    Count firstkey(const Vec& u) const {
        Count key=0;
        for(int i=1;i<n;++i)if(u[i]){
            int k=mod(u[i]/t,t);
            if(Tt>>i&1){
                int q=primes[1],z=abs(u[i]);
                int a=0,b=0;
                while(z%3==0)z/=3,++a;
                while(z%q==0)z/=q,++b;
                assert(z==1 && 1<=a && a<=3 && 1<=b && b<=2);
                k=1+4*(a-1)+2*(b-1)+(u[i]<0);
            }
            key|=Count(k)<<(4*i);
        }
        return key;
    }
    int slot(Count v) const {
        // Low-bit multiplication is used only for hashing.
        return int((v*11400714819323198485ULL)>>(64-scale));
    }
    void initialize(const Mat &B_, int n_, int t_, Triple masks) {
        ++epoch;
        n=n_;B=B_; t=t_; Tq=masks[1]; Tt=masks[2]+1;
        all=((1<<n)-1)^Tt;
        cycle=stepQ(t,primes[1]);
        for(int i=0;i<n;i++)step[i]=(Tq>>i&1)?cycle:2;
        assert(cycle<=6);
        base=16*first_level*primes[1]*primes[1];
        assert(base<=10800);
        for(int i=0;i<n;++i) {
            int l1=0;
            for(int j=0;j<n;++j) {
                l1+=abs(B[i][j]);
                assert(!(B[i][j]%2) || (B[i][0]%2 && B[0][j]%2));
                if(B[0][j]%2)assert((B[i][j]-B[i][0])%2==0);
            }
            assert(l1<=16);
        }
        int r=t%base;
        period=1;
        while(r!=1)++period,r=r*t%base;
        assert(period%cycle==0&&period<=180); prepare();
    }
    // Parallel independent additions in base 32, one digit per row.
    // Each digit before reduction is <= 2(t-1). Adding 16-t sets
    // the top bit of precisely those digits that need t subtracted.
    using Pack = __uint128_t;
    static constexpr int W=5;
    static constexpr Pack ONE=((Pack(1)<<(16*W))-1)/((1u<<W)-1);
    static constexpr Pack TOP=ONE<<(W-1);
    static constexpr Pack unit(int i) { return Pack(1)<<(W*i); }
    static constexpr Pack lane(int i) { return Pack((1u<<W)-1)<<(W*i); }
    Pack add(Pack p, Pack q) {
        Pack r=p+q;
        Pack flags=((r+offset)&TOP)>>(W-1);
        return r-flags*t;
    }
    Pack offset,fullmask;
    Pack tables[16][16]{},columns[16]{};
    void prepare() {
        assert(t<=16);
        fullmask=0;
        memset(tables,0,sizeof(tables));
        offset=ONE*(16-t);
        for(int i=0;i<n;++i) {
            fullmask|=lane(i);
            for(int j=0;j<n;++j)for(int r=0;r<t;++r)
                tables[i][r]|=unit(j)*mod(B[j][i]*r,t);
        }
    }
    // Enumerate every subset batch of the available positions.
    // target packs the numerators modulo t and removed masks all
    // positions for which this divisibility is no longer needed.
    bool recurse(int active,int batch,Pack removed, Pack target,int live, int layer,int R,const Vec &res,const Vec &sum,int gap){
        while(active) {
            int j=__builtin_ctz(active);
            active&=active-1;
            if(recurse(active,batch|(1<<j),removed|lane(j),add(target,columns[j]),live,layer,R,res,sum,gap))return true;
        }
        if(target&(~removed))return false;
        int rest=live^batch;
        Vec after=res,fresh=sum;
        for(int b=batch;b;b&=b-1) {
            int j=__builtin_ctz(b);
            chosen[j]=layer;
            for(int i=0;i<n;++i) {
                int z=B[i][j]*x[j];
                after[i]+=z;
                fresh[i]+=z*R;
            }
        }
        int nonzero=0;
        for(int b=rest;b;b&=b-1) {
            int i=__builtin_ctz(b);
            assert(!(after[i]%t));
            after[i]/=t;nonzero|=after[i];
        }
        // A whole period without any change after all live residuals
        // vanish would return to exactly the same search state.
        int nextgap=(batch||nonzero)?0:gap+1;
        if(nextgap>=period)return false;
        for(int i=0;i<n;++i)fresh[i]%=base;
        return descend(rest,layer+1,R*t%base,after,fresh,nextgap);
    }
    bool descend(int live, int layer,int R,const Vec &res,const Vec &sum,int gap) {
        ++nodes;
        if(layer>1)advanced=true;
        if(!live) {
            for(int i=0;i<n;++i)if(sum[i]%md[i])return false;
            return true;
        }
        Pack target=0,removed=fullmask;
        for(int b=live;b;b&=b-1) {
            int i=__builtin_ctz(b);
            target|=unit(i)*mod(res[i],t);
            removed^=lane(i);
        }
        return recurse(live&mask[layer%cycle],0,removed,target,live,layer,R,res,sum,gap);
    }
    bool matches(const Vec &u) {
        trials++;
        advanced=false;
        memset(mask,0,sizeof(mask));
        Vec res{},sum{};
        for(int i=0;i<n;++i) {
            int a=u[i], v=0;
            while(a%t==0)++v,a/=t;
            x[i]=a;
            md[i]=16*abs(a);
            assert(base%md[i]==0);
            if(v){
                columns[i]=tables[i][mod(a,t)];
                assert((all>>i&1) && v<=step[i]);
                for(int j=v;j<=cycle;j+=step[i])mask[j%cycle]|=1<<i;
                chosen[i]=-1;
            }else {
                assert(Tt>>i&1);
                chosen[i]=0;
                for(int j=0;j<n;++j)sum[j]+=B[j][i]*a;
            }
        }
        for(int i=0;i<n;++i) if(all>>i&1){
            assert(!(sum[i]%t));
            res[i]=sum[i]/t;
        }
        if(descend(all,1,t,res,sum,0)) {
            ++passes;
            if(passes<=2) {
                cout<<"FOUND "<<n<<" : ";
                for(int i=0;i<n;++i)cout<<x[i]<<"*"<<t<<"^"<<chosen[i]<<' ';
                cout<<endl;
            }
            return true;
        }
        return false;
    }
};
Layers layers;

struct Solver {
    int n, full;
    Vec m{};
    Mat A{},B{};
    bool group;
    Counts& tally;
    // degrees[t] avoids primes[t] for t=0,1,2. The last list avoids none.
    vector<int> degrees[4];
    map<Triple,List> cache;

    Solver(const Form& F,int size):n(F.n),full((1<<n)-2),m(F.m),
               A(F.A),group(size==16),tally(counts[size]) {
        ++tally.forms;
        for (int i=0;i<n;++i) for (int j=0;j<n;++j)
            B[i][j]=A[i][j]*m[j]*F.c[j];
        int r=primes[2];
        for(int a=1;a<=first_level;a*=3)for(int b:{1,primes[1],primes[1]*primes[1]})
        for(int v=0,z=1;v<=stepQ(r,primes[1]);++v,z*=r) {
            if((a>1)+(b>1)+(z>1)<2)continue;
            int t=(a==1?0:b==1?1:z==1?2:3);
            if(v>2&&t!=1)continue;
            degrees[t].push_back(a*b*z);
            degrees[t].push_back(-a*b*z);
        }
    }

    // Test consistency of B u = 0 outside {0} union S modulo p,
    // with u_0=1 and u supported on {0} union S.
    bool consistent(int S,int p) {
        Mat C{};
        int rows=0;
        for (int i=1;i<n;++i) if (!((S>>i)&1)) {
            for (int j=0;j<n;++j) C[rows][j]=mod(B[i][j],p);
            ++rows;
        }
        int k=0;
        for (int j=1;j<n;++j) if ((S>>j)&1) {
            int t=k;
            while (t<rows && !C[t][j]) ++t;
            if (t==rows) continue;
            swap(C[t],C[k]);
            for (int i=k+1;i<rows;++i) if (C[i][j]) {
                int a=C[i][j];
                for (int h=0;h<n;++h)
                    C[i][h]=mod(C[k][j]*C[i][h]-a*C[k][h],p);
            }
            ++k;
        }
        for (int i=k;i<rows;++i) if (C[i][0]) return false;
        return true;
    }

    vector<Triple> supports(const Form& F) {
        vector<Triple> ans;
        vector<array<bool,3>> admissible(full+1);
        int lower=(group ? 3 : 1);
        for (int S=2;S<=full;S+=2) {
            int w=0;
            for (int j=1;j<n;++j) if ((S>>j)&1) w+=m[j];
            if (w<lower || (group && w>9)) continue;
            admissible[S][0]=consistent(S,3);
            for (int r:allowed) if (consistent(S,r)) {
                admissible[S][1]=admissible[S][2]=true;
                break;
            }
        }
        List autos=isometries(F,F);
        auto move_mask=[&](int mask,const Vec& perm) {
            int r=0;
            for (int j=1;j<n;++j) if ((mask>>j)&1) r|=1<<perm[j];
            return r;
        };
        set<Triple> used;
        for (int a=2;a<=full;a+=2) if (admissible[a][0]) {
            int bc=full^a;
            for (int b=bc;b;b=(b-1)&bc) if (admissible[b][1]) {
                int left=bc^b;
                for (int c=left;c;c=(c-1)&left)
                    if (admissible[c][2] && !used.count({a,b,c})) {
                        ans.push_back({a,b,c});
                        for (auto& p:autos)
                            used.insert({move_mask(a,p),move_mask(b,p),move_mask(c,p)});
                    }
            }
        }
        return ans;
    }

    // At least one nonunit omitting r must be principal at r.
    // Matching representatives permit an overestimate of multiplicity.
    bool contact(const Vec& v,int S,int r) const {
        for(int i=1;i<n;++i) if(S>>i&1) {
            int c=B[0][i]/(m[i]*A[0][i]);
            int d=c*abs(v[i]), H=c;
            for(int j=d;j%3==0;j/=3) H*=3;
            int n0=0;
            for(int j=1;j<n;++j) if(S>>j&1) {
                int f=B[0][j]/(m[j]*A[0][j]);
                if(f*abs(v[j])==d)n0+=m[j];
            }
            if(needed(r,H)<=n0) return true;
        }
        return false;
    }
    const List& choices(int t,int S,int h) {
        auto [it,fresh]=cache.try_emplace(Triple{t,S,h});
        auto& out=it->second;
        if (!fresh) return out;
        Vec v{};
        if(t<3) {
            // Solve the support equations over the residue field.
            // Assign degrees freely at nonpivots, then recover the
            // admissible residues at the pivots.
            int p=primes[t];
            Mat C{};int pivot[16]={},rows=0,r=0,avail=S;
            for(int i=1;i<n;++i)if(!(S>>i&1)){
                for(int j=0;j<n;++j)C[rows][j]=mod(B[i][j],p);
                ++rows;
            }
            for(int j=1;j<n;++j)if(S>>j&1){
                int k=r;
                while(k<rows&&!C[k][j])++k;
                if(k==rows)continue;
                swap(C[r],C[k]);
                int inv=1;
                while(C[r][j]*inv%p!=1)++inv;
                for(int h=0;h<n;++h)C[r][h]=C[r][h]*inv%p;
                for(int i=0;i<rows;++i)if(i!=r && C[i][j]){
                    int b=C[i][j];
                    for(int h=0;h<n;++h)C[i][h]=mod(C[i][h]-b*C[r][h],p);
                }
                pivot[r++]=j;
                avail^=1<<j;
            }
            for(int i=r;i<rows;i++)if(C[i][0])return out;
            vector<int> choices[16][32];
            for(int i=1;i<n;++i)if(S>>i&1) for(int x:degrees[t]) {
                if(group && (x-A[i][h])%4)continue;
                choices[i][0].push_back(x);
                choices[i][mod(x,p)].push_back(x);
            }
            function<void(int,int)> fill=[&](int free,int z) {
                if(free) {
                    int j=__builtin_ctz(free);
                    for(int x:choices[j][0]){v[j]=x;fill(free^(1<<j),z);}
                } else if(z<r) {
                    int j=pivot[z];
                    int64_t rem=-C[z][0];
                    for(int k=avail;k;k&=k-1) {
                        int idx=__builtin_ctz(k);
                        rem-=int64_t(C[z][idx])*v[idx];
                    }
                    int b=mod(rem,p);
                    if(!b)return;
                    for(int x:choices[j][b]){v[j]=x;fill(0,z+1);}
                } else if(!t||contact(v,S,p))out.push_back(v);
            };
            fill(avail,0);
            return out;
        }

        // A remaining single orbit, whose degrees have all three primes.
        assert(t==3 && S && !(S&(S-1)));
        int j=__builtin_ctz(S);
        for(int a:degrees[t]){
            if(group&&(a-A[j][h])%4)continue;
            v[j]=a;
            out.push_back(v);
        }
        return out;
    }

    // Meet in the middle at the necessary congruence B u = 0 mod 16.
    Count key(const Vec& u,int sign) {
        Count k=0;
        for (int i=0;i<n;++i) {
            int64_t a=0;
            for (int j=0;j<n;++j) a+=int64_t(B[i][j])*u[j];
            k=(k<<4)+mod(sign*a,16);
        }
        return k;
    }

    void emit(const vector<const List*>& factors,int unit,const function<void(const Vec&)>& use) const {
        Vec x{};
        x[0]=unit;
        function<void(int)> go=[&](int r){
            if(r==int(factors.size())){use(x);return;}
            for(auto &v:*factors[r]){
                for(int i=0;i<n;++i)x[i]+=v[i];
                go(r+1);
                for(int i=0;i<n;++i)x[i]-=v[i];
            }
        };
        go(0);
    }

    void verify(vector<const List*> parts) {
        sort(parts.begin(),parts.end(),[](auto a,auto b){ return a->size()>b->size(); });
        vector<const List*> halves[2];
        Count sizes[2]={1,1};
        for (auto p:parts) {
            int i=(sizes[0]>sizes[1]);
            halves[i].push_back(p);
            assert(!p->size() || sizes[i]<=numeric_limits<Count>::max()/p->size());
            sizes[i]*=p->size();
        }
        assert(!sizes[1] || sizes[0]<=(numeric_limits<Count>::max()-tally.combinations)/sizes[1]);
        tally.combinations+=sizes[0]*sizes[1];
        int left=(sizes[0]>sizes[1]);
        struct Item{Count signature;Vec value;};
        map<Count,vector<Item>> stored;
        emit(halves[left],1,[&](const Vec &x){
            stored[key(x,1)].push_back({layers.firstkey(x),x});
        });
        // Lifting exponents by an even amount either preserves this
        // key or flips the top bit at exactly the odd rows.
        Count alt=0;
        if(primes[2]*primes[2]%16!=1) {
            for(int i=0;i<n;++i) alt=16*alt+(B[i][0]%2)*8;
        }
        emit(halves[1-left],0,[&](const Vec &y){
            Count probe=key(y,-1);
            for(Count flag:{Count(0),Count(1)}) {
                if(flag&&!alt)continue;
                auto pos=stored.find(probe^(alt*flag));
                if(pos==stored.end()) continue;
                Count v=layers.firstkey(y);
                tally.reduced+=pos->second.size();
                for(const auto &item:pos->second){
                    Count signature=v|item.signature;
                    int i=layers.slot(signature);
                    if(layers.stamp[i]==layers.epoch && layers.entry[i]==signature){
                        ++layers.skipped;
                        continue;
                    }
                    Vec u{};
                    for(int j=0;j<n;++j)u[j]=item.value[j]+y[j];
                    if(layers.matches(u))++tally.solutions;
                    if(!layers.advanced){
                        layers.stamp[i]=layers.epoch;
                        layers.entry[i]=signature;
                    }
                }
            }
        });
    }

    void run(const vector<Triple>& possible) {
        for (auto T:possible) {
            bool ok=true;
            for (int j=1;j<3;++j) {
                int w=0,H=0;
                for (int l=1;l<n;++l) if((T[j]>>l)&1) {
                    w+=m[l];
                    if(B[0][l]>m[l]*A[0][l])H+=m[l];
                }
                const int r=primes[j];
                if(needed(r,first_level)>w && needed(r,2*first_level)>H)ok=false;
                if(!consistent(T[j],r))ok=false;
            }
            if(!ok)continue;
            layers.initialize(B,n,primes[2],T);
            for (int h=0;h<(group ? n : 1);++h) if (m[h]==1) {
                vector<const List*> parts;
                for (int t=0;t<3;++t) {
                    auto& part=choices(t,T[t],h);
                    if (part.empty()) break;
                    parts.push_back(&part);
                }
                if (parts.size()!=3) continue;
                int rest=full^T[0]^T[1]^T[2];
                for (int j=1;j<n;++j) if ((rest>>j)&1)
                    parts.push_back(&choices(3,1<<j,h));
                verify(parts);
                for(int j=0;j<3;++j)if(parts[j]->size()>100000)
                    cache.erase(Triple{j,T[j],h});
            }
        }
    }
};

struct TestCase {
    Form F;
    int size;
    vector<Triple> possible;
};
vector<TestCase> tests;
void prepare() {
    vector<pair<int,Form>> all;
    for (auto sizes:vector<pair<int,int>>{{4,1},{4,3},{8,0}}) {
        auto [odd,high]=sizes;
        for (auto& F:small_forms(odd,high))all.push_back({odd+high,F});
    }
    for (auto e:vector<vector<int>>{{16},{8,2},{4,4},{4,2,2},{2,2,2,2}})
        for (auto& F:group_forms(e)) all.push_back({16,F});
    primes={3,5,7};
    for(auto& f:all){
       auto& F=f.second;
       tests.push_back({F,f.first,Solver(F,f.first).supports(F)});
    }
}
int main() {
    allowed={5,7,11,13};
    prepare();
    cout<<"q t H labels forms representatives modulo16 surviving"<<endl;
    for (auto p : vector<Triple>{{5,7,27},{5,11,9},{5,13,9},{7,11,9}}) {
        auto [q,t,H]=p;
        primes={3,q,t};
        first_level=H;
        for(auto &c : counts)c=Counts{};
        for(auto& e:tests)Solver(e.F,e.size).run(e.possible);
        for(int size:{5,7,8,16}){
            auto z=counts[size];
            cout<<q<<' '<<t<<' '<<H<<' '<<size<<' '<<z.forms<<' '
                <<z.combinations<<' '<<z.reduced<<' '<<z.solutions<<endl;
            assert(!z.solutions);
        }
    }
    assert(!layers.passes);
    cout<<"All "<<layers.trials+layers.skipped<<" congruence matches excluded, "<<layers.skipped<<" first-layer rejections reused, "
        <<layers.nodes<<" layer visits"<<endl;
}
