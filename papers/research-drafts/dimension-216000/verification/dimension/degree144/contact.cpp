// Neutral fifth blocks after active.py.
// Build with c++ -std=c++17 -O3 contact.cpp -o contact
// Run ./contact <contact.in >contact.out
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;

using Int = int64_t;
struct Carrier {
    int f, active, m, parity, b, x, twice;
};

map<tuple<int,int,int,int>, vector<Carrier>> pool;
Int options[3][17];
int n,t,w,N,H,J,pivot;
Int fixed_h, A[25][25], M[25], h[25], g[25], z[25];
int residue[25];
Int count_deg[253], count_out[253];

bool hit(int mask, int i) { return (mask >> i) & 1; }
int signum(Int x) { return x > 0 ? 1 : -1; }
bool allowed(Int x) { return abs(x)>2 && 3528%x==0; }

// The intersection with P_3, tested against columns fixed at three.
bool full_test(int mask, int p) {
    for (int i=0;i<N;++i) if (h[i]%(p*p)==0) {
        Int sum=0;
        for (int j=0;j<n;++j)
            if (hit(mask,j)) sum+=A[i][j]*h[j];
        if (sum%(p*p)) return false;
    }
    return true;
}

void intersections(int m, int second, int size) {
    // y is m times the averaged signed column on the neutral orbits.
    const bool active = J>=n;
    const int sign = H==252 ? -1 : 1;
    Int y[25]={};
    for (int i=0;i<n;++i) {
        for (int j : {J,second}) if (j>=0) {
            assert(M[j]*A[j][i]%M[i]==0);
            y[i]+=M[j]*A[j][i]/M[i]*sign*signum(h[j]);
        }
        if (g[i]==8 && y[i]%2) return;
    }
    if (!active) for (int i=n;i<N;++i) {
        Int a=A[i][J]*signum(h[J]);
        if (second>=0) a+=A[i][second]*signum(h[second]);
        if (g[i]==8 && a%2) return;
    }

    int can=0;
    for (int i=0;i<n;++i)
        if (i!=J && i!=second && g[i]<=4 && abs(h[i])!=4 &&
             (g[i]!=4 || y[i]%2==0)) can|=1<<i;
    for (int R=can;R;R=(R-1)&can) {
        // Transport of K_5 d_P on the intersection with P.
        int parity=-1;
        bool ok=true;
        for (int i=0;i<N;++i) {
            Int a=0;
            for (int j=0;j<n;++j)
                if (hit(R,j)) a+=A[i][j]*h[j];
            if (a%g[i]) { ok=false; break; }
            int bit=abs(a/g[i])%2;
            if (hit(R,i) && bit!=1) { ok=false; break; }
            if (i==J || i==second) {
                if (parity<0) parity=bit;
                if (parity!=bit) { ok=false; break; }
            }
        }
        if (!ok) continue;

        Int cost=0, D=0, zmod=0, kmod=0, kres=0;
        for (int i=0;i<n;++i) if (hit(R,i)) {
            assert(M[i]*y[i]%m==0);
            Int orbit=M[i]*y[i]/m;
            cost+=orbit*y[i];
            D+=orbit*5*h[i];
            zmod=gcd(zmod,orbit*5*h[i]/g[i]);
            kmod=gcd(kmod,orbit*g[i]);
            kres+=orbit*g[i];
        }
        assert(cost%size==0 && kmod>0 && zmod>0);
        auto entry=pool.find({active,m,parity,cost/size});
        if (entry==pool.end()) continue;
        for (auto e : entry->second) {
            if (H==252 && e.f!=6) continue;
            if ((2*D+1260*size*e.twice)%(32*zmod)) continue;
            if ((4*size*e.x+kres)%(2*kmod)) continue;

            int canT=0;
            for (int i=0;i<n;++i) if (h[i]%3) canT|=1<<i;
            for (int T=canT;;T=(T-1)&canT) {
                if (full_test(T,3)) {
                    Int D3=0;
                    for (int i=0;i<n;++i)
                        if (hit(R&T,i)) D3+=M[i]*y[i]/m*5*h[i];
                    if (e.f!=4 || ((D+e.x)%21==0 && (D3+e.x)%9==0)) {
                        ++count_out[H];
                        cout<<e.f<<" "<<active<<" "<<m<<" "<<parity<<" "
                            <<e.b<<" "<<e.x<<" "<<e.twice<<" "<<H<<" "
                            <<size<<" "<<D<<" "<<D3;
                        for (int i=0;i<n;++i)
                            if (hit(R,i))
                                cout<<" "<<abs(h[i])<<" "<<M[i]<<" "
                                    <<y[i]*signum(h[i])<<" "<<hit(T,i);
                        cout<<"\n";
                    }
                }
                if (!T) break;
            }
        }
    }
}

void check() {
    if (pivot>=0) {
        Int a=-fixed_h;
        for (int i=0;i<n;++i)
            if (i!=pivot) a-=A[J][i]*h[i];
        if (a%A[J][pivot]) return;
        h[pivot]=a/A[J][pivot];
        if (!allowed(h[pivot])) return;
    }
    // Tame rows determine their degrees and wild rows annihilate h_N.
    for (int i=n;i<N;++i) {
        Int a=0;
        for (int j=0;j<n;++j) a-=A[i][j]*h[j];
        if (i>=n+t) {
            if (a) return;
        } else {
            if (!allowed(a)) return;
            h[i]=a;
        }
    }
    if (h[J]!=fixed_h) return;
    for (int i=0;i<n;++i) {
        Int a=0;
        for (int j=0;j<N;++j) a+=M[j]*A[j][i]*h[j];
        if (a%(25*M[i]*h[i])) return;
        z[i]=a/(25*M[i]);
    }
    for (int i=0;i<N;++i) {
        Int a=0;
        for (int j=0;j<n;++j) a+=A[i][j]*z[j];
        if (a!=h[i]) return;
        g[i]=h[i]&-h[i];
    }
    ++count_deg[H];
    intersections(M[J],-1,1);
    if (H==252) {
        if (M[J]%2==0) intersections(M[J]/2,-1,2);
        for (int j=J+1;j<N;++j)
            if ((j<n)==(J<n) && abs(h[j])==H && M[j]==M[J])
                intersections(M[J],j,2);
    }
}

void fill_degrees(int i) {
    if (i==N) { check(); return; }
    if (i==J) { h[i]=fixed_h; fill_degrees(i+1); return; }
    if (i==pivot || (i>=n && i<n+t)) { fill_degrees(i+1); return; }
    for (Int x : options[residue[i]]) {
        h[i]=x;
        fill_degrees(i+1);
    }
}

int main() {
    ios::sync_with_stdio(false);
    int count;
    cin>>count;
    for (int i=0;i<count;++i) {
        Carrier e;
        cin>>e.f>>e.active>>e.m>>e.parity>>e.b>>e.x>>e.twice;
        pool[{e.active,e.m,e.parity,e.b}].push_back(e);
    }
    for (int r : {1,2}) for (auto &x : options[r]) cin>>x;
    assert(cin);
    while (cin>>H>>n>>t>>w>>J>>fixed_h>>pivot) {
        N=n+t+w;
        assert(n>0 && N<=25 && 0<=J && J<N);
        for (int i=0;i<N;++i) cin>>M[i];
        for (int i=0;i<N;++i) cin>>residue[i];
        for (int i=0;i<N;++i)
            for (int j=0;j<n;++j) cin>>A[i][j];
        assert(cin);
        fill_degrees(0);
    }
    assert(cin.eof());
    for (int H0 : {4,36,252})
        cerr<<"distinguished degree "<<H0<<" choices "<<count_deg[H0]
            <<" output "<<count_out[H0]<<"\n";
}

