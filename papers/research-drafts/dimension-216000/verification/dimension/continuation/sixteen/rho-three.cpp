// First phase of rho-three.py.  All coordinates after the vacuum use
// the sign for which the vacuum column of 27W has positive entries.
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>

using namespace std;
using LL = long long;
struct Row { int d, k, u, w, n; };

// On each of S, M and Y keep all the dot products needed before v
// has been specified.  Here d is the residue s_i or m_i, or zero on Y.
struct Side {
    int index, kk=0, kd=0, dd=0, du=0, dw=0;
    int ku=0, kw=0, uw=0, uu=0, ww=0, one=0, two=0;
    int loS=0, loM=0, hiS=0, hiM=0, hiY=0;
    vector<Row> rows;
    explicit Side(int i) : index(i) {}
    void add(Row r, int sign) {
        auto [d,k,u,w,n] = r;
        n *= sign;
        int cap = (36-k*k)/9;
        kk += n*k*k;
        kd += n*k*d; dd += n*d*d;
        du += n*d*u; dw += n*d*w;
        ku += n*k*u; kw += n*k*w;
        uw += n*u*w; uu += n*u*u; ww += n*w*w;
        one += n*(k%2); two += n*(k==2);
        int a=(abs(u)+1)/2, b=(abs(w)+1)/2;
        loS += n*a; loM += n*b;
        hiS += n*(cap-b-k%2); hiM += n*(cap-a-k%2);
        hiY += n*(cap-a-b);
    }
};

int level, sgn;
int res(int z, int n) { return (z%n+n)%n; }
int degree(int d, int k) {
    if (d==0) return 0;
    for (int v : {2,4,8,16}) {
        int a = (v-sgn*k)%3==0 ? v : -v;
        if ((a-d)%5==0) return a*12;
    }
    abort();
}
vector<Row> types(int side) {
    vector<Row> L;
    for (int k : {5,4,2,1}) {
        for (int d : {-2,-1,0,1,2}) if ((side==2)==(d==0)) {
            int n0 = abs(degree(d,k))==24 ? 2 : 1;
            int cap = (36-n0*k*k)/9-k%2;
            int m = side==1 ? d : 0, s = side==0 ? d : 0;
            for (int u=-6; u<=6; u++) for (int w=-6; w<=6; w++) {
                if ((u-m+k)%5 || (w-(level==3 ? -s : 2*s+m))%5) continue;
                if ((abs(u)+1)/2+(abs(w)+1)/2>cap) continue;
                L.push_back({d,k,u,w,n0});
            }
        }
    }
    return L;
}
using Key = tuple<int,int,int,int>;
map<Key,vector<Side>> classes;
vector<Side> ygroup[36];

// Gram for e_0, s/3, m/3, using all known contributions from B=T-9I.
bool gram(int A, const Side& s, const Side& m, const Side& y) {
    LL g=A-9;
    LL x=324-g*g-9*(s.kk+m.kk+y.kk);
    LL p=36*s.dd-s.kd*s.kd-9*(s.uu+m.uu+y.uu);
    LL q=36*m.dd-m.kd*m.kd-9*(s.ww+m.ww+y.ww);
    if (min({x,p,q})<0) return false;
    LL a=-g*s.kd-9*(s.ku+m.ku+y.ku);
    LL b=-g*m.kd-9*(s.kw+m.kw+y.kw);
    LL c=-s.kd*m.kd-9*(s.uw+m.uw+y.uw);
    if (x*p<a*a || x*q<b*b || p*q<c*c) return false;
    return (x*p-a*a)*q-x*c*c-p*b*b+2*a*b*c>=0;
}

// The two lifts of A modulo 25.  The first input is the sum on S,
// the second the sum on M.
int lift(const Side& s, const Side& m, int t, int delta) {
    return res(delta+9-72*(s.kd+t*m.kd)
               -1296*(s.du+t*(s.dw+m.du)+t*t*m.dw)
               +144*delta*(s.dd+t*t*m.dd),25);
}
int plusT() { return level==3 ? -2 : 1; }
int minusDelta() { return level==3 ? -18 : -9; }
int keyM(const Side& m) {
    // In the difference of the two lifts use s.dw=m.du.  What is
    // left on S alone is 144*(18-minusDelta())*s.dd.
    Side dummy(0);
    dummy.dw=m.du;
    return res(lift(dummy,m,plusT(),18)-lift(dummy,m,2,minusDelta()),25);
}
void output(int A, const Side& s, const Side& m, const Side& y) {
    cout<<level<<" "<<A;
    for (const Side* p : {&s,&m,&y}) {
        cout<<" "<<p->rows.size();
        for (auto r:p->rows) cout<<" "<<r.d<<" "<<r.k<<" "<<r.u<<" "<<r.w<<" "<<r.n;
    }
    cout<<"\n";
}
void done(const Side& s) {
    if (s.index==2) {
        ygroup[s.kk].push_back(s);
        return;
    }
    if (s.index==1) {
        if (res(s.kd,5)!=(level==3 ? 1 : 3)) return;
        classes[{s.du,keyM(s),s.kk,s.one}].push_back(s);
        return;
    }
    int key=res(-144*(18-minusDelta())*s.dd,25);
    for (auto it=classes.lower_bound({s.dw,key,0,0}); it!=classes.end(); it++) {
        auto [dw,k,km,om]=it->first;
        if (dw!=s.dw || k!=key) break;
        int room=35-s.kk-km;
        if (2*room<s.one+3*om || room<2*om) continue;
        for (auto& m:it->second) {
            if (m.loS>s.hiM || m.hiS<s.loM) continue;
            int a=lift(s,m,plusT(),18);
            if ((a-9+36*s.kd)%5) continue;
            for (int A=a-25; A<=26; A+=25) {
                if (A<-8 || (A-sgn)%3) continue;
                int budget=36-((A-9)*(A-9)+8)/9-s.kk-km;
                if (2*budget<s.one+3*om || budget<2*om) continue;
                if (!gram(A,s,m,Side(2))) continue;
                for (int ky=2*om; ky<=budget; ky++) {
                    assert(ky<=35);
                    for (auto& y:ygroup[ky]) {
                        if ((A+y.one-1)%2 || 2*y.two<om) continue;
                        if (y.loS>s.hiY || y.loM>m.hiY || y.hiS<s.one || y.hiM<om) continue;
                        // The sums of u and w have the parities of the sums of their squares.
                        if ((m.kd-y.ww)%2 || (s.kd-y.uu)%2) continue;
                        if (gram(A,s,m,y)) output(A,s,m,y);
                    }
                }
            }
        }
    }
}
void make(const vector<Row>& L, int first, Side& r) {
    if (r.index==1 && r.kk+2*r.one>35) return;
    if (r.index==0 && r.kk+(r.one+1)/2+(r.loM+2)/3>35) return;
    done(r);
    for (int j=first; j<(int)L.size(); ++j) {
        auto p=L[j];
        for (int g=p.n; g*p.k*p.k+r.kk<=35; g+=L[j].n) {
            p.n=g;
            r.add(p,1); r.rows.push_back(p);
            make(L,j+1,r);
            r.rows.pop_back(); r.add(p,-1);
        }
    }
}
int main() {
    for (level=3; level<=9; level+=6) for (sgn=1; sgn<=2; sgn++) {
        classes.clear();
        for (auto& group:ygroup) group.clear();
        for (int i : {2,1,0}) {
            Side s(i);
            make(types(i),0,s);
        }
    }
}
