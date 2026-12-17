// Exact orbit compression on {0} union S_5 union S_7.
// Takes profiles.py's output and supplies complete.py's input.
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

using namespace std;
constexpr int N = 10;  // central size <= 8, plus one exterior orbit
using Row = array<int, N>;
using Matrix = array<Row, N>;
using Gram = array<array<long long, N>, N>;

// Fraction-free symmetric elimination on the upper triangle.  With
// 'kernel', require a null vector nonzero in the last coordinate.
bool psd(Gram B, int n, bool kernel = false) {
    long long den = 1;
    for (int i = 0; i < n; ++i) {
        long long p = B[i][i];
        if (p < 0) return false;
        if (!p) {
            for (int j = i+1; j < n; ++j)
                if (B[i][j]) return false;
            continue;
        }
        if (kernel && i == n-1) return false;
        for (int j = i+1; j < n; ++j) for (int k = j; k < n; ++k) {
            __int128 v = (__int128)p*B[j][k] - (__int128)B[i][j]*B[i][k];
            assert(v % den == 0);
            v /= den;
            constexpr long long bound = 100000000000000000LL;
            assert(-bound < v && v < bound);
            B[j][k] = v;
        }
        den = p;
    }
    return true;
}

struct Table {
    int n, l;
    Row m{}, d{}, h{}, free_cost{};
    Matrix A{};
    vector<pair<int,int>> choices[N][N];

    // Signed normalization.  Both A_ij=x and A_ji=y are determined.
    void entry_list(int i, int j) {
        auto& z = choices[i][j];
        z.clear();
        for (int x = -9; x <= 9; ++x) {
            if ((x-l*m[j])%3 || (x*m[i])%m[j]) continue;
            int y = x*m[i]/m[j];
            if ((y-l*m[i])%3) continue;
            if ((i == j ? (x-3)*(x-3) : x*y) <= 36)
                z.emplace_back(x,y);
        }
    }

    // The prime p intersection with vacuum and nonvacuum indices [a,b).
    bool residue(int i, int p, int a, int b) const {
        int s = h[i];
        for (int j = a; j < b; ++j) s += (A[i][j]+3*(i==j))*d[j];
        return s%p == 0;
    }

    // Reverse the order to place the vacuum last.
    bool spectrum(int r, bool kernel = false) const {
        Gram low{}, high{};
        for (int i=0; i<r; ++i) for (int j=i; j<r; ++j) {
            int u = r-1-i, v = r-1-j;
            low[i][j]  = m[u]*(3*(i==j)+A[u][v]);
            high[i][j] = m[u]*(9*(i==j)-A[u][v]);
        }
        return psd(low,r,kernel) && psd(high,r);
    }
};

// Enumerate each separate intersection, filling the lower triangle.
struct Star : Table {
    int p;
    vector<Matrix> output;

    void fill(int i, int j) {
        if (i == n) {
            if (spectrum(n,true)) output.push_back(A);
            return;
        }
        for (auto [x,y] : choices[i][j]) {
            int w = i==j ? (x-3)*(x-3) : x*y;
            if (w > free_cost[i] || w > free_cost[j]) continue;
            A[i][j] = x;
            A[j][i] = y;
            if (i == n-1 && !residue(j,p,1,n)) continue;
            free_cost[i] -= w;
            if (i != j) free_cost[j] -= w;
            if (i != j) fill(i,j+1);
            else if (i+1 == n || spectrum(i+1)) fill(i+1,1);
            free_cost[i] += w;
            if (i != j) free_cost[j] += w;
        }
    }

    Star(const Table& t, int prime, int a, int b) : p(prime) {
        n = b-a+1;
        A[0][0] = h[0] = l = t.l;
        m[0] = d[0] = 1;
        for (int i=1; i<n; ++i) {
            m[i]=t.m[i+a-1]; d[i]=t.d[i+a-1]; h[i]=t.h[i+a-1];
            A[0][i]=m[i]*h[i]; A[i][0]=h[i];
            free_cost[i] = 36-m[i]*h[i]*h[i];
            for (int j=1; j<=i; ++j) entry_list(i,j);
        }
        fill(1,1);
    }
};

struct Complete : Table {
    int split, key;
    Gram G{};

    // With m[n] fixed, list possible rows of a new orbit.  No diagonal
    // entry for the new orbit is needed.  Use G - m c^t c >= 0.
    void extend(int j, int cost) {
        if (j == n) {
            Gram B = G;
            for (int u=0; u<n; ++u) for (int v=u; v<n; ++v)
                B[u][v] -= m[n]*A[n][u]*A[n][v];
            if (!psd(B,n)) return;
            cout << ' ' << m[n];
            for (int i=0; i<n; ++i) cout << ' ' << A[n][i];
            return;
        }
        for (auto [x,y] : choices[n][j]) {
            if (x*y > cost || m[n]*x*x > G[j][j]) continue;
            A[n][j] = x;
            if (!j) h[n] = x;
            if (j==split-1 && !residue(n,5,1,split)) continue;
            if (j==n-1 && !residue(n,7,split,n)) continue;
            extend(j+1,cost-x*y);
        }
    }

    void emit() {
        cout << key << ' ' << split << ' ' << n;
        for (int i=0; i<n; ++i)
            cout << ' ' << d[i] << ' ' << h[i] << ' ' << m[i];
        for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
            cout << ' ' << A[i][j];
            int delta = 27*(i==j)+6*A[i][j];
            for (int k=0; k<n; ++k) delta -= A[i][k]*A[k][j];
            G[i][j] = m[i]*delta;
        }
        for (m[n]=1; m[n]<=2; ++m[n]) {
            for (int j=0; j<n; ++j) entry_list(n,j);
            extend(0,36);
        }
        cout << '\n';
    }

    // Join two intersection matrices by filling the rectangle between them.
    void join(int i, int j) {
        if (i == n) {
            emit();
            return;
        }
        for (auto [x,y] : choices[i][j]) {
            int w = x*y;
            if (w > free_cost[i] || w > free_cost[j]) continue;
            A[i][j] = x;
            A[j][i] = y;
            if (i==n-1 && !residue(j,7,split,n)) continue;
            if (j==split-1 && !residue(i,5,1,split)) continue;
            free_cost[i] -= w;
            free_cost[j] -= w;
            if (j < split-1) join(i,j+1);
            else if (spectrum(i+1)) join(i+1,1);
            free_cost[i] += w;
            free_cost[j] += w;
        }
    }

    void use_star(const Matrix& B, int a, int b) {
        for (int i=a; i<b; ++i) {
            A[i][0]=h[i]; A[0][i]=m[i]*h[i];
            free_cost[i] = 36-m[i]*h[i]*h[i];
            for (int j=a; j<b; ++j) {
                int u = i-a+1, v = j-a+1;
                int x = A[i][j] = B[u][v];
                free_cost[i] -= i==j ? (x-3)*(x-3) : x*B[v][u];
            }
        }
    }

    bool run() {
        int a,b;
        if (!(cin >> key >> l >> a >> b)) return false;
        split = a+1;
        n = split+b;
        assert(a>0 && b>0 && n<=8);
        for (int i=1; i<n; ++i) cin >> d[i] >> h[i] >> m[i];
        assert(cin);
        A[0][0] = h[0] = l;
        d[0] = m[0] = 1;
        for (int i=split; i<n; ++i)
            for (int j=1; j<split; ++j) entry_list(i,j);
        Star five(*this,5,1,split), seven(*this,7,split,n);
        for (const Matrix& B : five.output) {
            use_star(B,1,split);
            for (const Matrix& C : seven.output) {
                use_star(C,split,n);
                join(split,1);
            }
        }
        return true;
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    while (true) {
        Complete next;
        if (!next.run()) break;
    }
    assert(cin.eof());
}
