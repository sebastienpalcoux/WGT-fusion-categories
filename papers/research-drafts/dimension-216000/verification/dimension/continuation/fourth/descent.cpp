// Input from python3 descent.py.  Compile with g++ -O3 -std=c++20.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using Int = std::int64_t;
using std::cin;
using std::cout;
constexpr int N = 8;     // At most 7 neutral low orbits and one high variable.
constexpr int guard = 38;
int p, s, L, n[N], t[N], F[N][N], A[N][N];
Int d[N], residual[N];
std::vector<Int> options[guard+1][N];

struct Counts {
    Int matrices = 0, nodes = 0, leaves = 0, hits = 0;
    int maximum = 0;
} stats[8];

int valuation(Int x) {
    return std::countr_zero(static_cast<std::uint64_t>(x));
}

void visit(int remaining, int low, int previous) {
    auto& c = stats[p];
    ++c.nodes;
    if (!remaining) {
        ++c.leaves;
        if (residual[L] % (p*p*d[L])) return;
        for (int j = 0; j < L; ++j) {
            if (residual[j] % (p*p*p*d[j])) return;
        }
        ++c.hits;
        cout << "hit p=" << p << " matrix=" << c.matrices;
        for (int j = 0; j <= L; ++j) cout << ' ' << d[j];
        cout << '\n';
        return;
    }

    int top = 64;
    for (int j = 1; j <= L; ++j) {
        if (remaining & (1<<j)) top = std::min(top, valuation(residual[j]));
    }
    if (top == 64) {
        // If only r remains, a zero partial sum cannot equal p(p-1+pc)r.
        if (remaining != (1<<L)) throw std::logic_error("unexpected zero partial rows");
        return;
    }
    if (top > guard) throw std::overflow_error("increase arithmetic width");
    c.maximum = std::max(top, c.maximum);
    for (int h = low; h <= top; ++h) {
        // Break ties in order of increasing index.
        for (int i = (h == low ? previous+1 : 1); i <= L; ++i) {
            if (!(remaining & (1<<i))) continue;
            int next = remaining ^ (1<<i);
            for (Int degree : options[h][i]) {
                d[i] = degree;
                for (int j = 0; j <= L; ++j) residual[j] += A[j][i]*degree;
                // Any lower-index unassigned variable must now have valuation > h.
                bool possible = true;
                for (int j = 1; j < i; ++j) {
                    if ((next & (1<<j)) && valuation(residual[j]) <= h) {
                        possible = false;
                        break;
                    }
                }
                if (possible) visit(next, h, i);
                for (int j = 0; j <= L; ++j) residual[j] -= A[j][i]*degree;
            }
        }
    }
}

int main() {
    while (cin >> p >> s >> L) {
        if ((p != 5 && p != 7) || L < 2 || L >= N || s < 1 || s > 6)
            throw std::logic_error("bad header");
        for (int i = 0; i < L; ++i) cin >> n[i];
        for (int i = 0; i < L; ++i) cin >> t[i];
        for (int i = 0; i < L; ++i)
            for (int j = 0; j < L; ++j) cin >> F[i][j];
        if (!cin) throw std::logic_error("truncated matrix");
        for (int i = 0; i < L; ++i) {
            if (t[i]*n[i] % s) throw std::logic_error("nonintegral weight");
            for (int j = 0; j < L; ++j) {
                A[i][j] = p*F[i][j] - t[i]*t[j]*n[j]/s - p*(p-1)*(i == j);
            }
            A[i][L] = p*p*t[i];
            A[L][i] = t[i]*n[i]/s;
        }
        A[L][L] = -p*(p-1);
        for (int i = 0; i <= L; ++i) {
            for (int j = 0; j <= L; ++j) {
                if (std::abs(A[i][j]) > 512) throw std::overflow_error("large coefficient");
            }
            residual[i] = A[i][0];
        }
        d[0] = 1;
        int q = 35/p;
        for (int h = 0; h <= guard; ++h) {
            for (int i = 1; i <= L; ++i) {
                options[h][i].clear();
                int target = i == L ? -1 : t[i];
                for (int m : {3, 9, q, q*q, 3*q, 9*q, 3*q*q, 9*q*q}) {
                    if (!h && m % (3*q)) continue;
                    for (Int x : {Int(m)<<h, -(Int(m)<<h)}) {
                        if ((x*t[0] - target) % p == 0) options[h][i].push_back(x);
                    }
                }
            }
        }
        ++stats[p].matrices;
        visit((1<<(L+1))-2, 0, 0);
    }
    for (int prime : {5, 7}) {
        auto& c = stats[prime];
        cout << "p " << prime << " matrices " << c.matrices
             << " nodes " << c.nodes << " leaves " << c.leaves
             << " maximum " << c.maximum << " survivors " << c.hits << '\n';
        if (c.matrices != (prime == 5 ? 33 : 327) || c.hits) return 1;
    }
}
