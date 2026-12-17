// Extends check_dyadic.cpp to all required replacement primes.
// Compile with c++ -std=c++17 -O3
// Run without arguments to check the complete prime table.
//
// A is the symmetric orbit average. m is orbit size, c is the
// two-part of each degree, and B = A diag(m_i c_i). For signed odd
// parts u, check 16 u_i divides (B u)_i for every i.
#include <algorithm>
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
// This version allows all ternary caps <=9 and two variable larger
// odd primes with degree powers up to their squares.
int needed(int r,int H) {
    if(r<=2*H) return 1;
    for(int m=1;m<r;++m)
        if((r-1)%m==0 && (r-1)/m<=H) return m;
    abort();
}
vector<int> allowed;
constexpr int first_level=9;

using Vec = array<int,16>;
using Mat = array<Vec,16>;
using Triple = array<int,3>;
using Count = uint64_t;
using List = vector<Vec>;
Triple primes;
int64_t bound;

struct Form {
    int n=0;
    Vec m{}, c{};
    Mat A{};
};

struct Counts {
    Count forms=0, combinations=0, reduced=0, solutions=0, unresolved=0;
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
        for (int a : {1,3,9}) for (int b:{1,primes[1],primes[1]*primes[1]})
        for(int z:{1,primes[2],primes[2]*primes[2]}) {
            int d=a*b*z;
            assert(0<d && d<=bound);
            if (bound%d==0 && (int(d%primes[0]==0)+int(d%primes[1]==0)+int(d%primes[2]==0)>=2)) {
                int t=0;
                while (t<3 && d%primes[t]==0) ++t;
                degrees[t].push_back(d);
                degrees[t].push_back(-d);
            }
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

    // Some nonunit omitted at r must also be principal at r.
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
        function<void(int)> extend=[&](int j) {
            if (j==n) {
                if (t<3) for (int i=1;i<n;++i) if (!((S>>i)&1)) {
                    int64_t sum=B[i][0];
                    for (int k=1;k<n;++k) sum+=int64_t(B[i][k])*v[k];
                    if (sum%primes[t]) return;
                }
                if(t>0 && t<3 && !contact(v,S,primes[t]))return;
                out.push_back(v);
                return;
            }
            if (!((S>>j)&1)) { extend(j+1); return; }
            for (int a:degrees[t]) {
                if (group && (a-A[j][h])%4) continue;
                v[j]=a;
                extend(j+1);
            }
        };
        extend(1);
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

    List sums(const vector<const List*>& factors,int unit) {
        Vec start{};
        start[0]=unit;
        List rows{start};
        for (auto part:factors) {
            List next;
            next.reserve(rows.size()*part->size());
            for (auto& x:rows) for (auto& y:*part) {
                Vec v{};
                for (int i=0;i<n;++i) v[i]=x[i]+y[i];
                next.push_back(v);
            }
            rows.swap(next);
        }
        return rows;
    }

    void verify(vector<const List*> parts) {
        sort(parts.begin(),parts.end(),[](auto a,auto b){ return a->size()>b->size(); });
        vector<const List*> halves[2];
        Count sizes[2]={1,1};
        for (auto p:parts) {
            int i=(sizes[0]>sizes[1]);
            halves[i].push_back(p);
            sizes[i]*=p->size();
        }
        tally.combinations+=sizes[0]*sizes[1];
        int left=(sizes[0]>sizes[1]);
        multimap<Count,Vec> stored;
        for (auto& x:sums(halves[left],1)) stored.emplace(key(x,1),x);
        for (auto& y:sums(halves[1-left],0)) {
            auto [lo,hi]=stored.equal_range(key(y,-1));
            for (auto it=lo;it!=hi;++it) {
                ++tally.reduced;
                Vec u{};
                for (int j=0;j<n;++j) u[j]=it->second[j]+y[j];
                bool ok=true;
                for (int i=0;i<n && ok;++i) {
                    int64_t sum=0;
                    for (int j=0;j<n;++j) sum+=int64_t(B[i][j])*u[j];
                    if (sum%(16LL*u[i])) ok=false;
                }
                if (ok) {
                    ++tally.solutions;
                    if(tally.unresolved<5) {
                        cout<<"survives size "<<(group?16:n);
                        for(int j=1;j<n;++j)cout<<" "<<u[j]<<"x"<<m[j]<<"/"<<B[0][j]/(m[j]*A[0][j]);
                        cout<<endl;
                    }
                    ++tally.unresolved;
                }
            }
        }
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
    primes={3,5,7}; bound=11025;
    for(auto& f:all){
       auto& F=f.second;
       tests.push_back({F,f.first,Solver(F,f.first).supports(F)});
    }
}
int test(Triple support, int64_t limit) {
    primes=support;
    bound=limit;
    cout << "primes " << primes[0] << " " << primes[1] << " " << primes[2]
         << "   odd parts dividing " << bound << endl;
    for (auto& c : counts) c=Counts{};
    for(auto& t:tests) Solver(t.F,t.size).run(t.possible);
    cout<<"labels  forms  tuples  modulo16  exact  unresolved\n";
    Count total=0;
    for (int s:{5,7,8,16}) {
        auto c=counts[s];
        cout<<s<<" "<<c.forms<<" "<<c.combinations<<" "
            <<c.reduced<<" "<<c.solutions<<" "<<c.unresolved<<endl;
        total+=c.unresolved;
    }
    return total!=0;
}

int main() {
 int failed=0;
 for(int r=5;r<=82;++r) {
    bool prime=true;
    for(int i=2;i*i<=r;++i) if(r%i==0)prime=false;
    if(prime && (needed(r,9)<=9 || needed(r,18)<=3)) allowed.push_back(r);
 }
 prepare();
 for(int t:allowed)for(int q:allowed) if(q<t) {
    failed |= test({3,q,t},9LL*q*q*t*t);
 }
 return failed;
}
