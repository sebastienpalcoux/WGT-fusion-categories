// Exhaustive denominator search for the square-dimension rank bound.
// The Python driver supplies the prime support, activity family,
// packets, and lower bounds on the unknown prime powers of M.
//
// Weight unit is 1/L^2. The terminal bucket contains EVERY b>K,
// with its weight rounded UP to the next multiple of the unit.
// Any visit to this bucket that cannot be excluded is reported to
// the driver. No limit on nodes, exponents, or running time is used.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Compile with assertions enabled
#endif
#ifdef WIDE
#include <gmpxx.h>
using Int = mpz_class;
int narrow(Int x) { return int(x.get_si()); }
#else
using Int = __int128_t;
int narrow(Int x) { return int(x); }
#endif
bool emit_prefixes = false;
Int least(Int x, Int y) { return x < y ? x : y; }
Int most(Int x, Int y) { return x > y ? x : y; }
constexpr int N = 8, MaxR = 80, Tmax = 32;

// Prime subsets use bits in increasing prime order. For these jobs
// every nonsingleton maximal support is a pair and at most one is odd.
struct Request {
    int mask;       // all these primes divide the denominator
    int allowed;    // no prime outside this set divides it
    int quota;
};
struct Entry {
    int b = 0, mask = 0;
    int v[N] = {};           // p-parts of b, as powers (not exponents)
    int a[N] = {};           // centered packet inverses
    Int cost[N] = {};        // isolated mixed-column costs
    bool can[Tmax] = {};
    bool active = false;
    Int wt = 0;
};
struct State {
    Int left = 0, lower = 1, active = 0;
    int prev = 0, run = 0;
    int used[Tmax] = {};
    // mx contains guaranteed prime powers. lower is their product.
    // Bit i of large means that the true p_i-part exceeds K.
    int large = 0, mx[N] = {};
    int at[N] = {}, om[N] = {}, hit[N] = {}, coom[N] = {}, nonodd = 0;
    // Isolated primes and their first pure denominators
    Int pure[N] = {}, cmix[N] = {};
    int lead_count[N] = {};
    int joint57=0;
    int outside5=0;
    int lead_required[N] = {};
    int pstart[N] = {}, pbest[N] = {};
    bool one_digit = false;
    int paired11 = 0, sign11 = 0, cross711 = 0;
    // Packet data: residual norm, cross-products, signed sum,
    // position count and distinct denominator count
    int rem[N] = {}, pt[N][N] = {}, seen[N] = {}, num[N] = {};
    Int s[N] = {};
    int freq1 = 0, freq2 = 0, dup7 = 0, fixed7 = 0, un57 = 0;
    // Counts for rows of denominators four and six
    int special4=0, specials4=0, foursix4=0, allhelpers = 0, halfhelpers = 0, six = 0, twelve = 0, eighteen = 0, cpairs = 0, pairs = 0;
    int allhb=0, triphb=0, sixhb=0, mixmax = 0, aux5 = 0, helperM = 0, mixready = 0, mixtens = 0, helpers = 0, even2 = 0, fourhits = 0, smallhits = 0;
    // Gauss-sum test, excluding the complete prime packets
    Int gbase = 1;
    int lc[N] = {}, extra[N] = {}, gcnt[N] = {};
};

int id, k, r, m, K, np, nq, off, lows[N], digit[N], exjob;
int p[N], j[N], edges[N], star[N], all, cover, isolated, sparse, prime, dense, J[N];
Int L, scale, tail;
int64_t visits, unresolved, complete;
vector<Request> Q;
vector<Entry> B;
vector<array<Int, Tmax>> floors;
int seq[MaxR], SQR[MaxR+1];
bool six711, narrow5;
int stripe, mustsingle, exact_six;
bool dual;
int definite[N];
int stage4[2],rem4[2],crt6;
int sparse_floor4[N];
bool short4, wide4;
vector<array<int,5>> floors4;
int triple_min;
bool fresh5, middle5, gramplus, splitk6;
bool joint78, lowjoint79, low71379; int lowbound79;
bool low57, joined, three5, early;
int three5cap;
bool paired511, moving11, single711;
int solo;
int hminimum[N];
int mixprime;
bool twentyten, unit71113, bundle6;
bool newfour, advanced, stronger, smallmix, sparse7three, shortfive, sparse713, twin7, rare, spare5, spare7, trio, both, loud11, lone23, smalliso, narrow3, focus, pooled, extended, lead5;

int packet_l1(const State& t, int i) {
    if (p[i] == 7 && j[i] == 2)
        return (2-t.freq1) + 2*(2-t.freq2);
    return t.rem[i];
}
int bits(int v) { return __builtin_popcount(v); }
Int absz(Int x) { return x < 0 ? -x : x; }
int maskof(int b) {
    int mask = 0;
    for (int i = 0; i < k; ++i)
        if (b % p[i] == 0) mask |= 1<<i;
    return mask;
}

bool readjob() {
    if (!(cin >> id >> r >> m >> k)) return false;
    assert(3 <= k && k <= N && r < MaxR);
    all = (1<<k)-1;
    cover = prime = np = 0;
    for (int i = 0; i < k; ++i) cin >> p[i];
    assert(p[0] == 2);
    cin >> nq;
    assert(nq <= N);
    int odd_edges = 0;
    for (int g = 0; g < nq; ++g) {
        int n;
        cin >> n;
        edges[g] = maskof(n);
        cover |= edges[g];
        assert(bits(edges[g]) == 2);
        if (n % 2) ++odd_edges;
    }
    assert(odd_edges <= 1);
    for (int i = 1; i < k; ++i) {
        star[i] = 1<<i;
        for (int g = 0; g < nq; ++g) if (edges[g]>>i & 1) star[i] |= edges[g];
    }
    for (int i = 0; i < k; ++i) {
        cin >> j[i];
        if (j[i]) {
            J[np++] = i;
            prime |= 1<<i;
        }
    }
    int d;
    cin >> d;
    dense = maskof(d);
    isolated = all ^ cover;
    sparse = isolated & ~prime & ~dense & ~1;
    if (p[1] == 3) sparse &= ~2;
    for (int i = 0; i < k; ++i) cin >> lows[i];
    for (int i = 0; i < k; ++i) cin >> digit[i];
    cin >> exjob;
    exact_six=0;
    for(int i=0;i<k;++i) if(digit[i]<0) {
        assert(r==78 && m==6 && !exjob && i>=2 && (sparse>>i&1) && -digit[i]<p[i]);
        exact_six|=1<<i;
        digit[i]=-digit[i];
    }
    wide4=r==78 && m==4 && k>=5 && (nq==0 || (nq==1 && edges[0]==3));
    three5 = k>=4 && m==3;
    three5cap=8;
    if (three5) {
        assert(lows[0]<=3);
        if (k==5 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==13 && j[3]==2 && j[4]==1 && sparse==4) {
            assert(lows[0]==2);
            three5cap=4;
            lows[2]=max(lows[2],5);
        }
    }
    fresh5 = k==5 && (r==76 || wide4 || ((r==77 || r==78) && (m<=3 || m==6))) && p[1]==3;
    if (k==4 && m==4 && nq==1 && edges[0]==3 && p[1]==3 && p[2]==5 && !dense &&
        ((p[3]==7 && sparse==12) || ((p[3]==11 || p[3]==7) && sparse==4 && j[3]==1) ||
            (p[3]==11 && j[2]==1 && sparse==8))) fresh5=true;
    gramplus = (r==76 || (r==77 || (r==78 && m==6))) && p[1]==3 && m==6 && k>=4 && k<=6 && lows[1]>=2 && odd_edges==0 && !dense;
    splitk6 = false;
    bool sparse_six = r!=78 && gramplus && nq==1 && edges[0]==3 && !exjob;
    bool six711s = sparse_six && k==5 && p[2]==5 && p[3]==7 && p[4]==11 && (lows[0]>=17 || lows[1]>=11);
    paired511 = six711s && j[3]==1 && sparse==20 && digit[2]==2 && digit[4]==1;
    single711 = six711s && j[2]==1 && j[4]==1 && sparse==8 && digit[3]==3;
    if (single711) lows[3]=max(lows[3],5);
    moving11 = six711s && j[2]==1 && j[4]==2 && sparse==8 && digit[3]==2;
    middle5 = r==75 && fresh5 && p[2]==5 && p[3]==11 && p[4]==13 && m==2 &&
           j[2]==1 && j[3]==1 && j[4]==1 && lows[1]>=3;
    if (middle5) lows[0]=max(lows[0],6);
    solo = 0;
    for (int i=2; i<k; ++i) {
        int u=p[i];
        hminimum[i]=3;
        if (j[i]==1 && (u==5 || u==11 || u==13 || u==17))
            hminimum[i]=u==17 ? 5:4;
        if (j[i]==2) hminimum[i]=4;
        if ((isolated>>i & 1) && ((sparse>>i & 1) || (j[i]%2)))
            solo|=1<<i;
    }
    pooled = k>=4 && m>=2 && p[1]==3 && !dense && odd_edges==0;
    extended = m==6 && k<=5 && p[1]==3 && odd_edges==0;
    focus = k==5 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==11
         && nq==1 && edges[0]==3 && j[2]==1 && (sparse&16)
         && ((sparse&8) || j[3]==2);
    lead5 = k==5 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==11
          && (sparse & 4) && j[3]==2 && j[4]==1;
    if (six711s && j[3]==2 && sparse==20 && digit[2]==2 && digit[4]==1) lead5=true;
    stripe=-1;
    if ((r<=74 || (m==4 && r==75)) && !exjob && (lows[0]>=17 || lows[1]>=11) && nq==1 && edges[0]==3 &&
        k>=4 && p[1]==3 && p[2]==5 && p[3]==7) {
        if (k==4 && m==2 && j[2]==1 && (sparse&8)) stripe=3;
        if (k==5 && m==4 && p[4]==11 && j[2]==1 && j[3]==1 && (sparse&16)) stripe=4;
        if (k==5 && m==6 && p[4]==11 && j[2]==1 && (sparse&8) && j[4]==2 &&
            digit[3]>=2) stripe=3;
        if (k==5 && m==4 && p[4]==11 && (sparse&4) && j[4]==1 &&
            (j[3]==1 || j[3]==2)) { stripe=2; lead5=true; }
    }
    focus = focus || (k==5 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 && j[3]==2);
    sparse713 = r<=75 && k==5 && m==4 && p[1]==3 && p[2]==5 && p[3]==7
                && p[4]==13 && j[2]==1 && sparse==24;
    focus = focus || sparse713;
    stronger = (r==76 || wide4) && k==6 && m==4 && p[1]==3 && p[2]==5 &&
               p[3]==7 && p[4]==11 && (p[5]==13 || p[5]==17);
    stronger = stronger || (((r==76 || wide4) || ((r==77 || (r==78 && m==6)) && m==6)) && k==5 && p[1]==3 && (m==4 || m==6));
    stronger = stronger || ((r==76 || wide4) && k==6 && m==4 && p[1]==3);
    newfour = (r==76 || r==77 || r==78) && k==4 && p[1]==3 && (m==4 || m==6);
    stronger = stronger || newfour;
    advanced = stronger || ((r==76 || wide4 || ((r==77 || r==78) && m<=3)) && k==5 && p[1]==3);
    focus = focus || stronger;
    sparse7three = r<=75 && k==6 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 &&
        p[4]==11 && p[5]==13 && j[2]==1 && j[4]==1 && j[5]==1 && sparse==8 &&
        lows[1]>=11;
    sparse713 = sparse713 || sparse7three;
    if (r==75 && stronger && k==6 && j[2]==1 && j[3] &&
        ((j[4]==1 && p[5]==17 && sparse==32) || sparse==48))
        sparse713=true;
    low57 = (r==76 || r==77 || r==78) && k==4 && m<=3 && p[1]==3 && p[2]==5 && p[3]==7 &&
        j[3]==1 && sparse==4;
    shortfive = low57 && (r==78 ? digit[2]==2 : (m==1 || (m==2 && (r<=76 || lows[1]>=8))));
    if (shortfive) stripe=2;
    if (low57 && m>=2) newfour=stronger=advanced=focus=true;
    if (r<=74 && k==5 && m==6 && p[1]==3 && p[2]==5 && p[3]==7) {
        if ((p[4]==13 && (j[3]==1 || j[3]==2) && sparse==20)
            || (p[4]==17 && j[2]==1 && sparse==24)) sparse713=true;
        if (p[4]==13 && j[3]==1 && j[4]==1 && sparse==4 &&
            (lows[0]>=80 || lows[1]>=80)) stripe=2;
    }
    dual=(r<=74 || (m==4 && r<=78)) && (r!=78 || digit[2]+digit[3]<=3) && nq==1 && edges[0]==3 && k==4 && p[1]==3 && p[2]==5 && sparse==12 &&
         ((m==4 && p[3]==7) || (m==6 && p[3]==11));
    if (k==4 && ((r==76 && nq==1 && edges[0]==3 && p[3]==11) ||
         (r==77 && (nq==0 || (nq==1 && edges[0]==3)) && (p[3]==11 || p[3]==13))) &&
        p[1]==3 && p[2]==5 && sparse==12 && m==6) {
        dual=true;
        assert(!exjob && digit[2]==1 && digit[3]==1);
        digit[2]=2;
    }
    if (moving11 && !exjob && (lows[0]>=17 || lows[1]>=11) && digit[3]>=2)
        stripe=3;
    if((r==76 || wide4) && m==4 && k==5 && p[1]==3 && p[2]==5 && p[3]==7 &&
              p[4]==13 && j[2]==1 && sparse==24 && (nq==0 || (nq==1 && edges[0]==3)) && digit[3]==1) sparse713=true;
    mustsingle=sparse713 ? sparse:0;
    if (r==78 && low57 && !m) mustsingle |= 4;
    if (low57 && r<=77 && !m && (r<=76 || lows[0]>=17 || lows[1]>=8)) mustsingle |= 4;


    if (gramplus && k==6) stronger=advanced=true;
    if(exact_six) {
        assert(gramplus && exact_six==sparse);
        for(int i=2;i<k;++i) if((exact_six>>i&1) && digit[i]==1) mustsingle |= 1<<i;
        if(k==5 && p[2]==5 && p[3]==7 && p[4]==11 && sparse==20 && j[3]) {
           lead5=true;
           if(digit[2]==2)paired511=true;
        }
        if(k==5 && p[2]==5 && p[3]==7 && p[4]==13 && sparse==20 && j[3] && digit[2]==1)sparse713=true;
        if(k==6 && p[2]==5 && p[3]==7 && j[2]==1 && mustsingle==sparse && p[4]==11 &&
           p[5]==13 && ((j[4]==1 && sparse==40) || (j[5]==1 && sparse==24))) splitk6=true;
    }
    if (sparse_six && k>=5 && (lows[0]>=17 || lows[1]>=11)) {
        if (k==5 && p[2]==5 && p[3]==7 && p[4]==11 && j[3] && sparse==20 && digit[2]==2 && digit[4]==1)
            mustsingle|=16;
        if (k==5 && p[2]==5 && j[2]==1 && sparse==24) {
            if (p[3]==7 && p[4]==13 && digit[3]==2 && digit[4]==1) mustsingle|=16;
            if ((p[3]==7 && (p[4]==17 || p[4]==19)) || (p[3]==11 && p[4]==13)) mustsingle|=24;
        }
        if (k==5 && p[2]==7 && p[3]==11 && p[4]==13 && j[2] && j[4]==1 && sparse==8)
            mustsingle|=8;
        if (k==6 && p[2]==5 && p[3]==7 && j[2]==1) {
            if (p[4]==11 && p[5]==13 && ((j[4]==1 && sparse==40) || (j[5]==1 && sparse==24))) {
                mustsingle|=sparse;
                splitk6=true;
            }
            if (p[4]==11 && p[5]==17 && j[4]==1 && j[5]==1 && sparse==8) mustsingle|=8;
            if (sparse==48 && j[3] && ((p[4]==11 && (p[5]==17 || p[5]==19)) || (p[4]==13 && p[5]==17))) {
                mustsingle|=48;
                if (j[3]==2) splitk6=true;
            }
        }
    }
    if (r==77 && gramplus && k==5 && p[2]==5 && p[3]==7 && !exjob &&
          (nq==0 || (nq==1 && edges[0]==3))) {
        if ((p[4]==13 && j[4]==1 && sparse==12) ||
            (p[4]==17 && (j[3]==1 || j[3]==2) && sparse==20)) {
            assert(lows[0]>=112 || lows[1]>=112);
            mustsingle|=sparse;
        }
        if(nq==0 && p[4]==13 && (j[3]==1 || j[3]==2) && sparse==20)
            sparse_six=true;
    }
    if (sparse_six && k==5 && p[2]==5 && p[3]==7 && p[4]==13 && j[3] && sparse==20) {
        // On this profile alone the driver supplies the exact digit sum at five.
        assert(lows[0]>=112 || lows[1]>=112);
        assert(lows[0]>=4 && (digit[2]==1 || digit[2]==2) && digit[4]==1);
        if (digit[2]==1) {
            mustsingle|=20;
            sparse713=true;
            if (j[3]==2) assert(lows[2]>=9 && lows[4]>=7);
        } else {
            mustsingle|=16;
            stripe=2;
        }
    }
    if (dual) {
        assert(((nq==1 && edges[0]==3) || (r==77 && m==6 && nq==0)) && !exjob);
        for (int i=2;i<4;++i) {
            if (digit[i]==1) mustsingle |= 1<<i;
            else {
                assert(stripe==-1 && digit[i]==2);
                stripe=i;
            }
        }
    }
    smalliso = k==4 && m==4 && (r<=77 || (r==78 && j[3]==1 && (sparse & 4) && lows[1]>=3 && lows[0]==2)) && p[1]==3 && p[2]==5 && p[3]==7 &&
        ((j[2]==1 && (sparse & 8)) || (j[3]==1 && (sparse & 4)));
    narrow3 = k==4 && m==3 && p[1]==3 && p[2]==5 && p[3]==7;
    joined = (r==76 || r==77) && k==4 && m<=2 && p[1]==3 && p[2]==7 && (p[3]==11 || p[3]==13)
             && j[2]==1 && j[3]==1 && nq==1 && edges[0]==3;
    early = m<=2 && k>=4 && p[1]==3 && !dense && nq==1 && edges[0]==3;
    if (early) pooled=advanced=true;
    twin7 = k==4 && m==2 && p[1]==3 && p[2]==7 && (p[3]==11 || p[3]==13)
                       && j[2]==1 && j[3]==1;
    if (twin7 && !exjob) lows[0]=max(lows[0],4);
    smallmix=false;
    if (r<=74 && k==4 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 && j[3]==1)
        for(int a=0;a<nq;++a) if(edges[a]==5) smallmix=true;
    if (r==75 && k==4 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 && nq==2 &&
        edges[0]==3 && ((j[3]==1 && edges[1]==5) || (j[2]==1 && edges[1]==9)))
        smallmix=true;
    smalliso=smalliso || smallmix || (dual && mustsingle==12);
    if (k==4 && m==4 && (r<=77 || (r==78 && lows[0]==2)) && nq==1 && edges[0]==3 && p[1]==3 && p[2]==5 && (p[3]==11 || p[3]==13)
        && ((sparse==4 && j[3]==1) || (sparse==8 && j[2]==1))) {
        assert(lows[0]==2);
        smalliso=true;
    }
    mixprime=smallmix && r==75 ? (j[3]==1 ? 5 : 7) : 0;
    if (r==75 && fresh5 && m==4 && p[2]==5 && p[3]==7 && p[4]==11 && j[3] && j[4]==1
         && star[2]==5 && lows[2]>=3) mixprime=5;
    assert(!(smalliso || narrow3) || lows[0]==2 || lows[0]==3);
    trio = (k == 5 && p[1] == 3 && p[2] == 5 && p[3] == 7 && p[4] == 13 &&
            j[2] == 1 && j[3] == 1 && j[4] == 1);
    loud11 = (k == 5 && p[1] == 3 && p[2] == 5 && p[3] == 7 && p[4] == 11 &&
              j[2] == 1 && j[3] == 1 && j[4] == 2);
    bool upper = (k == 5 && p[1] == 3 && p[2] == 5 && p[3] == 7 &&
                  (p[4] == 17 || p[4] == 19) && j[2] == 1 && j[3] == 1 && j[4] == 1);
    six711 = k==5 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==11
        && j[2]==1 && j[3]==1 && (sparse&16);
    bundle6=k==6 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==11 &&
            (p[5]==13 || p[5]==17) && j[2]==1;
    twentyten=r==75 && fresh5 && m==4 && p[2]==5 && p[3]==7 && p[4]==11 && j[3]==1 && j[4]==1
               && star[2]==5 && lows[2]==1;
    if (r==75 && fresh5 && m==4 && p[2]==5 && p[3]==7 && p[4]==11 && j[3]==1 &&
        (((sparse&4) && (j[4]==1 || j[4]==2)) || (j[4]==1 && star[2]==5)))
        six711=true;
    unit71113=(r==75 || (r==76 || wide4)) && fresh5 && m==4 && p[2]==7 && p[3]==11 && p[4]==13
                && j[2]==1 && j[3]==1 && j[4]==1;
    if (unit71113) six711=true;
    if ((r==76 || wide4) && m==4 && p[1]==3 && k>=5) {
        if (k==5 && p[2]==5 && p[3]==7 && (p[4]==11 || p[4]==13) &&
                 sparse==4 && j[3]==1 && j[4]) six711=true;
        if (k==5 && p[4]==11 && j[4]==2) moving11=true;
        if (k==5 && p[2]==5 && p[3]==7 && p[4]==11 && nq==1 &&
            edges[0]==3 && !exjob && (lows[0]>=17 || lows[1]>=11)) {
            if (sparse==4 && j[3]==1 && j[4]==1) { stripe=2; lead5=true; }
            if (sparse==16 && j[2]==1 && j[3]==1) stripe=4;
        }
        if (odd_edges==0 && !dense && (nq==0 || (nq==1 && edges[0]==3))) {
            if (k==5 && sparse==16 && ((p[2]==5 && j[2]==1 && p[3]==11 && j[3]==1 && p[4]==17) ||
                    (p[2]==7 && j[2]==2 && p[3]==11 && j[3]==1 && p[4]==13))) mustsingle|=16;
            if (k==6 && p[2]==5 && p[3]==7 && p[5]==17 && (p[4]==11 || p[4]==13) &&
                  j[2]==1 && (j[3]==1 || j[3]==2) && ((j[4]==1 && sparse==32) ||
                   (p[4]==11 && j[5]==1 && sparse==16))) mustsingle|=sparse;
        }
    }
    if((r==76 || wide4) && m==4 && p[1]==3 && nq==1 && edges[0]==3 &&
           k>=5 && p[2]==5 && p[3]==7 && p[4]==(k==5?13:11)) {
        if(k==5 && ((sparse==20 && j[3]==2) || (sparse==24 && j[2]==1)))mustsingle|=16;
        if(k==6 && sparse==48 && j[3] && j[2]==1 && p[5]==13)mustsingle|=48;
    }
    stage4[0]=stage4[1]=1;rem4[0]=rem4[1]=0;
    if((r==76 || wide4) && m==4 && k>=5 && p[1]==3 && nq==1 && edges[0]==3 && !dense) {
        auto crt4=[&](int a,int h,int b,int g) {
            stage4[0]=h;rem4[0]=a;stage4[1]=g;rem4[1]=b;
        };
        if(k==5 && p[2]==5 && p[3]==7) {
            if(p[4]==13 && sparse==8 && j[2]==1 && j[4]==1) crt4(0,2,0,4);
            if(p[4]==11 && sparse==16 && j[3]==1 && j[2]==1 && stripe==4) crt4(6,11,0,1);
            if(p[4]==13 && sparse==4 && j[3]==1 && j[4]==1) crt4(0,2,0,1);
            if(p[4]==13 && sparse==24 && j[2]==1 && digit[3]==1) crt4(0,2,0,2);
            if(p[4]==17 && sparse==8 && j[2]==1 && j[4]==1) crt4(2,4,0,2);
        }
        if(k==5 && p[2]==5 && p[3]==11 && p[4]==17 && j[2]==1 && j[3]==1 && sparse==16) crt4(1,2,2,4);
        if(k==5 && p[2]==7 && p[3]==11 && p[4]==13 && j[2]==2 && j[3]==1 && sparse==16) crt4(6,12,3,6);
        if(k==6 && p[2]==5 && p[3]==7 && p[4]==11 && p[5]==17 && j[2]==1 && j[3]==2 && j[5]==1 && sparse==16) crt4(13,22,1,2);
        if(unit71113) crt4(2,12,1,6);
        if(k==6 && p[2]==5 && p[3]==7 && p[4]==11 && j[2]==1) {
            if(p[5]==13 && sparse==8 && j[4]==1 && j[5]==1) crt4(1,2,1,4);
            if(p[5]==13 && !sparse && j[3]==1 && j[4]==1 && j[5]==2) crt4(4,12,4,12);
            if(p[5]==13 && sparse==48 && (j[3]==1 || j[3]==2)) crt4(j[3]==1?3:1,6,1,2);
            if(p[5]==17 && sparse==32 && j[3]==1 && j[4]==1) crt4(1,2,3,4);
        }
        for(int i=0;i<2;++i) {
            if(!exjob) while(lows[i]%stage4[i]!=rem4[i]) ++lows[i];
            else if(lows[i]%stage4[i]!=rem4[i])stage4[i]=1,rem4[i]=0;
        }
    }
    narrow5=((r==76 || wide4) && m==4 && k==5 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==13 &&
             j[3]==1 && j[4]==1 && sparse==4 && nq==1 && edges[0]==3 && !exjob);
    if(r==77 && m==4 && k==5 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==13 && j[3]==1 && j[4]==1 && sparse==4 && nq==1 && edges[0]==3 && exjob && (lows[0]>=17 || lows[1]>=11))
        narrow5=true;
    if(narrow5 && digit[2]==1) {
        mustsingle|=4;
        stage4[1]=2;rem4[1]=0;
        if(lows[1]%2) ++lows[1];
    }
    if((r==76 || wide4) && m==4 && k==6 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==11 &&
          j[2]==1 && j[3]==1 && j[4]==1 && ((p[5]==13 && j[5]==2)||(p[5]==17 && sparse==32)))
          six711=true;
    short4=wide4 && p[1]==3 && !dense;
    if(short4) {
        if(k==6 && p[2]==5 && p[3]==7 && p[4]==11 && p[5]==13 &&
           j[2]==1 && j[4]==1 && j[5]==1 && sparse==8 && digit[3]==1 && nq==1) mustsingle|=8;
        if(k==5 && p[2]==5 && p[3]==7 && p[4]==17 && j[2]==1 && j[4]==1 && sparse==8 &&
           digit[3]==1 && nq==1) mustsingle|=8;
    }
    for(int i=2;i<k;++i) {
        sparse_floor4[i]=1;
        if((short4 || exact_six) && (sparse>>i & 1)) {
            for(int a=0;a<=(lows[i]-1)/2;++a) {
                if(sparse_floor4[i]>300000000/p[i]) {sparse_floor4[i]=300000001;break;}
                sparse_floor4[i]*=p[i];
            }
        }
    }
    both = trio || loud11 || upper;
    if (r==77 && p[1]==3 && nq==1 && edges[0]==3 && !dense && !exjob) {
        if (k==5 && p[2]==5 && p[3]==7 && p[4]==13 && m==0 && j[2]==1 && j[3]==1 && sparse==16) {
            mustsingle|=16;
            six711=true;
        }
        if (k==5 && p[2]==5 && p[3]==7 && p[4]==13 && m==3 && j[3]==1 && j[4]==1 && sparse==4) six711=true;
        if (k==6 && p[2]==5 && p[3]==7 && p[4]==11 && p[5]==13 && m==2 && j[2]==1 && j[3]==1 && j[4]==1 && sparse==32) {
            fresh5=true;
            mustsingle|=32;
            six711=true;
        }
    }
    joint78 = r==77 && nq==1 && edges[0]==3 && !dense && !exjob && k>=5 &&
        p[1]==3 && p[2]==5 && p[3]==7 && j[2]==1 &&
        ((k==5 && p[4]==13 && ((m==0 && sparse==16 && j[3]==1) ||
                               (m==2 && sparse==8 && j[4]==1))) ||
         (k==6 && p[4]==11 && p[5]==13 && m==2 && sparse==32 && j[3]==1 && j[4]==1));
    if (joint78) {
        assert(lows[0]>=118 && lows[1]>=20);
        stage4[0]=stage4[1]=2;rem4[0]=rem4[1]=k==6;
        for(int i=0;i<2;++i) lows[i]+=lows[i]%2!=rem4[i];
        advanced=true;
    }
    lowjoint79 = r==78 && m<=3 && k>=5 && p[1]==3 && p[2]==5 && p[3]==7 && j[2]==1 &&
         nq==1 && edges[0]==3 && !dense;
    low71379=lowjoint79 && m==2 && k==5 && p[4]==13 && j[4]==1 && sparse==8;
    if(low71379) {
        assert(!exjob && lows[0]>=118 && lows[1]>=26);
        stage4[0]=stage4[1]=2;rem4[0]=rem4[1]=0;
        mustsingle|=8;
    }
    lowbound79=0;
    if(lowjoint79) {
        int shift=max(lows[0],(3*lows[1])/2);
        lowbound79=(5<<min(26,max(0,(shift-7)/4)));
        if(k==6 && j[3]==1 && p[4]==11 && (p[5]==13 || p[5]==17)) {
            fresh5=true;
            if(j[4]==1 && ((m<=2 && sparse==32 && p[5]==13) || (p[5]==17 && j[5]==1)))six711=true;
            if(m<=2 && p[5]==13 && (j[4]==1 || j[5]==1)) mustsingle|=sparse;
        }
        if(k==5 && p[4]==13 && j[3]==1 && sparse==16) {
            six711=true;
            if(!m) mustsingle|=16;
        }
        advanced=true;
    }
    if (loud11 && nq==1 && edges[0]==3) pooled=true;
    lone23 = (p[1] == 3);
    for (int g = 0; g < nq; ++g)
        if ((edges[g]&1) && edges[g] != 3) lone23 = false;
    crt6=0;
    if((r==77 || (r==78 && m==6)) && gramplus && k==5 && lone23 && !exjob && mustsingle==sparse && sparse) {
        if(p[2]==5 && p[3]==7 && p[4]==13) {
            if(sparse==12 && j[4]==1) crt6=1;
            if(sparse==20 && (j[3]==1 || j[3]==2)) crt6=1+j[3];
        }
        if(p[2]==5 && p[3]==7 && p[4]==17) {
            if(sparse==20 && (j[3]==1 || j[3]==2)) crt6=3+j[3];
            if(sparse==24 && j[2]==1) crt6=6;
        }
        if(p[2]==5 && p[3]==11 && p[4]==13 && j[2]==1 && sparse==24) crt6=7;
        if(p[2]==7 && p[3]==11 && p[4]==13 && j[2]==2 && j[4]==1 && sparse==8) crt6=8;
        if(crt6) {
            stage4[0]=(crt6==8?6:2);stage4[1]=2;
            rem4[1]=(crt6>=7);
            for(int i=0;i<2;++i) while(lows[i]%stage4[i]!=rem4[i]) ++lows[i];
        }
    }
    if(exact_six && k==5 && p[2]==5 && p[3]==7 && j[2]==1 && digit[3]<=2 &&
       ((p[4]==13 && sparse==24 && digit[3]==2) || (p[4]==17 && sparse==8 && digit[3]==2 && j[4]==1) ||
           (p[4]==19 && sparse==24 && digit[3]==1))) {
        stage4[0]=stage4[1]=2;rem4[0]=0;rem4[1]=p[4]==19;
    }
    if(exact_six && k==5 && p[2]==7 && p[3]==11 && p[4]==13 && sparse==8 && j[2]==1 && j[4]==1) {
        stage4[0]=stage4[1]=2;rem4[0]=0;rem4[1]=1;
    }
    spare5 = k == 4 && m >= 4 && p[1] == 3 && p[2] == 5 && p[3] == 7 && j[2];
    spare5 = spare5 || trio;
    spare7 = false;
    for (int i = 0; i < k; ++i)
        if (p[i] == 7 && j[i] == 2) spare7 = true;
    // Gap between consecutive reciprocal denominators in a signed triple.
    triple_min=1;
    if (gramplus) {
        int64_t h=0;
        for(int i=0;i<k;++i) {
            int64_t H=1;
            constexpr int64_t cap=2LL*300000000*300000001+1;
            for (int t=0;t<lows[i] && H<cap;++t) H=(H>cap/p[i]) ? cap : H*p[i];
            h=max(h,H);
        }
        int a=0,b=300000001;
        while(b-a>1) {
            int64_t d=(a+b)/2;
            if(2*d*(d+1)<h) a=d; else b=d;
        }
        triple_min=b;
    }
    assert(cin);
    return true;
}

int centered_inverse(int v, int h) {
    assert(gcd(v,h) == 1);
    int s = h, t = v%h;
    int64_t a = 0, c = 1;
    while (t) {
        int q = s/t;
        s -= q*t;
        swap(s,t);
        a -= q*c;
        swap(a,c);
    }
    if (a < 0) a += h;
    assert(a*v % h == 1);
    return int(2*a > h ? a-h : a);
}

// Precompute a candidate. The fixed entries are the fours and all
// prime packets. Every later b is at least six and is not prime.
bool make(Entry& x, int b, bool fixed=false) {
    x.b = b;
    x.mask = maskof(b);
    if (b == 6 && find(edges, edges+nq, x.mask) == edges+nq) return false;
    int y = b;
    for (int i = 0; i < k; ++i) {
        x.v[i] = 1;
        while (y % p[i] == 0) {
            x.v[i] *= p[i];
            y /= p[i];
        }
        if (three5 && !i && x.v[i]>three5cap) return false;
        if ((smalliso || narrow3) && !i && x.v[i]>(1<<lows[0])) return false;
    
        if (x.v[i] == 1) continue;
        if (!fixed && b == p[i]) return false;
        if (j[i]) {
            if (x.v[i] != p[i]) return false;
            if (!fixed) {
                int a = centered_inverse(b/p[i], p[i]);
                if (a*a > j[i]*(p[i]-j[i])) return false;
                x.a[i] = a;
            }
        } else if ((sparse>>i & 1) && x.v[i] == p[i]) {
            return false;
        }
    }
    if (y != 1) return false;
    if (twentyten && x.v[2]>5) return false;
    if (exjob && (mixprime || ((r==76 || wide4) && m==4 && k>=5)))
        for (int i=0;i<k;++i) if (x.v[i]>definite[i]) return false;
    if ((fresh5 || low57 || joined || bundle6) && !fixed) {
        for (int i=2;i<k;++i) if (x.a[i]) {
            if (j[i]==1 && x.a[i]*x.a[i]>p[i]-3) return false;
            if ((p[i]==7 || p[i]==11) && j[i]==2 && abs(x.a[i])>2) return false;
            if (p[i]==7 && b<42) return false;
            if (r==78 && low57 && p[i]==7 && b<=14000) return false;
        }
        if (p[2]==5 && j[2]==1 && p[3]==7 && j[3]==2
            && x.a[2]*x.a[3] > 0) return false;
    }
    if(short4 || exact_six) for(int i=2;i<k;++i) {
        if(((mustsingle>>i & 1) || (i==4 && stripe==4) || (exact_six && paired511 && i==2)) &&
           x.v[i]>1 && x.v[i]<sparse_floor4[i]) return false;
    }
    if(exact_six && !fixed && (lows[0]>=112 || lows[1]>=112)) {
        for(int i=2;i<k;++i)if(j[i]==1 && x.v[i]>1) {
            if(p[i]==5)return false;
            if(p[i]==7 && (b<(lows[1]>=112?3143:189) || abs(x.a[i])>1))return false;
        }
    }
    if(short4 && !fixed && r==78) for(int i=2;i<k;++i) {
        if(p[i]==5 && j[i]==1 && x.a[i] && (lows[0]>=112 || lows[1]>=112)) return false;
        if(p[i]==7 && j[i]==2 && x.a[i] && (lows[0]>=55 || lows[1]>=37)) return false;
    }
    if (single711 && x.v[3]>1 && x.v[3]<343) return false;
    if (sparse713 && lows[3]>=7 && x.v[3]>1 && x.v[3]<2401) return false;
    if (sparse713 && m==6 && k==5 && p[2]==5 && p[3]==7 && p[4]==13 && j[3]==2 &&
        ((x.v[2]>1 && x.v[2]<3125) || (x.v[4]>1 && x.v[4]<28561))) return false;
    if (gramplus && !fixed && b<triple_min) {
        for(int i=2;i<k;++i) if (p[i]==7 && j[i]==2 && x.a[i]) return false;
    }
    if(!fixed && lowjoint79 && b%5==0 && b<=lowbound79) return false;
    if (!fixed && loud11 && b%5==0) return false;
    if (middle5 && !fixed && b%5==0 && b<(lows[1]>=11 ? 83886080 : 47185920)) return false;
    if (!fixed && trio && m && b%5 == 0) {
        int a = __builtin_ctz(b), u=0, v=x.v[1];
        while (v>1) {++u; v/=3;}
        int c=b/x.v[0]/x.v[1]/5;
        if (!(c==1 && ((a%12==0 && a>=12 && u%12==2) || (a%12==6 && u%12==4))) &&
            !(c==7 && ((a%12==11 && u%12==0) || (a%12==3 && u%12==4))) &&
            !(c==13 && ((a%12==9 && u%12==0) || (a%12==11 && u%12==4)))) return false;
    }
    if (bits(x.mask) > 1) {
        for (int i = 0; i < k; ++i) {
            if (!(isolated>>i & 1) || j[i] || x.v[i] == 1) continue;
            int h = x.v[i], a = centered_inverse(b/h, h);
            x.cost[i] = Int(a)*a*(scale/(Int(h)*h));
        }
    }
    x.active = !(x.mask & prime) && (!(x.mask & isolated) || bits(x.mask) == 1);
    for (size_t g = 0; g < Q.size(); ++g)
        x.can[g] = (x.mask & Q[g].mask) == Q[g].mask && !(x.mask & ~Q[g].allowed);
    if (mixprime && x.v[0]!=2)
        for (size_t g=0;g<Q.size();++g) if (Q[g].quota>=16 && (Q[g].mask&1) &&
                !(Q[g].mask&2)) x.can[g]=false;
    assert(L % b == 0);
    x.wt = scale/(Int(b)*b);
    return true;
}

void raise_part(State& t, int i, int h) {
    if (h <= t.mx[i]) return;
    assert(h % t.mx[i] == 0 && L % h == 0);
    t.lower = t.lower/t.mx[i]*h;
    t.mx[i] = h;
    t.at[i] = t.om[i] = t.hit[i] = t.coom[i] = 0;
    if (i == 0) {
        t.nonodd = 0;
        fill(t.coom, t.coom+k, 0);
    }
}

// Extend the prefix. A false result rules out all its completions.
bool add(State& t, const Entry& x, bool fixed=false) {
    if ((fresh5 || bundle6) && !fixed && p[2]==5 && j[2]==1 && p[3]==7 && j[3]==2) {
        if (x.a[2] && x.a[3]) {
            if (t.joint57 && t.joint57 != x.b) return false;
            t.joint57=x.b;
        } else if (x.a[2]) {
            if (++t.outside5>3) return false;
        }
    }
    if (!fixed && loud11) {
        // The four H5 positions have denominators larger than every cutoff.
        if (x.a[3] && t.seen[3]>=5) return false;
        if (x.a[4]) {
            if (abs(x.a[4])==1) {
                if (t.sign11 && t.paired11!=x.b) return false;
                t.paired11=x.b;
                if (++t.sign11>2) return false;
            } else if (abs(x.a[4])!=2 || (t.seen[4]-t.sign11)>=3) return false;
            if (x.a[3] && ++t.cross711>4) return false;
        }
    }
    if (moving11 && !fixed && x.a[4]) {
        if (abs(x.a[4])==1) {
            if (t.sign11 && t.paired11!=x.b) return false;
            t.paired11=x.b;
            if (++t.sign11>2) return false;
        } else if (abs(x.a[4])!=2 || (t.seen[4]-t.sign11)>=4) return false;
    }
    if(short4 && stripe==2 && t.pstart[2] && t.one_digit &&
       t.pstart[2]<sparse_floor4[2]) return false;
    if (stripe>=0 && t.pstart[stripe]) {
        int b=t.pstart[stripe], q=p[stripe];
        int64_t square=int64_t(b)*b;
        if (t.prev==b && x.b!=b && t.run==q) {
            if (square*q>K) t.large|=1<<stripe;
            else raise_part(t,stripe,int(square*q));
        }
        if (t.one_digit && x.v[stripe]>square/q) return false;
    }
    if ((fresh5 || low57 || short4 || exact_six) && sparse && x.b!=t.prev && t.prev) {
        for (int i=2;i<k;++i) if ((sparse>>i & 1) && t.pstart[i]==t.prev) {
            int p0=p[i], r0=t.run, c=(r0+p0-1)/p0;
            int64_t D=t.prev;
            // Lemma sq:short-run. The driver checked the total pure count.
            if (c>=p0 || r0!=p0*c) return false;
            if ((exact_six>>i&1) && (c>digit[i] || (lead5 && i==2 && c<digit[i] && c+2>digit[i])))return false;
            t.lead_count[i]=r0;
            int n=0;
            int upper=c;
            assert(upper==min(p0-1,r0/(p0-1)));
            if (digit[i]>upper || (lead5 && i==2 && upper<2)) {
                if (c>=p0-1) return false;
                n=max(n,(p0-1)*max(digit[i]-c,lead5 && i==2 ? 2:1));
                if (D*D > K/p0) t.large|=1<<i;
                else raise_part(t,i,int(D*D*p0));
            }
            t.lead_required[i]=n+r0;
            if (t.lead_required[i]>r) return false;
        }
    }
    t.run = t.prev == x.b ? t.run+1 : 1;
    if (stripe>=0 && x.mask==(1<<stripe) && (!t.pstart[stripe] || t.pstart[stripe]==x.b)) {
        int q=p[stripe], limit=(stripe==2 && m==4 && !dual ? 3:2)*q;
        if (t.run>limit) return false;
        if (advanced && stripe==3 && k==5 && x.b==49 && t.run>7) return false;
        if (t.run>=2*q && (dual || !(k==4 && stripe==3))) t.one_digit=true;
    }
    if (!fixed || x.b == 4) {
        t.gbase = t.gbase/gcd(narrow(t.gbase%x.b), x.b)*x.b;
        for (int i = 0; i < k; ++i) if (x.v[i] > 1) {
            if (x.v[i] > t.lc[i]) {
                t.lc[i] = x.v[i];
                t.gcnt[i] = t.extra[i] = 0;
            }
            if (x.v[i] == t.lc[i]) {
                ++t.gcnt[i];
                t.extra[i] |= x.mask;
            }
        }
    }
    t.helpers += (x.mask == 3 && x.b % 12 == 0 && x.v[1] == 3) ||
                 (extended && x.b>6 && x.b%6==0 && x.v[1]==3);
    if (smalliso && x.b==8 && t.run>3) return false;
    t.six += x.b == 6;
    if (x.b>6 && x.b%6==0) {
        ++t.sixhb;
        if(x.v[1]==3) {
           ++t.allhb;
           if(x.b>12 && t.run%3==0) ++t.triphb;
        }
    }
    if (x.b>6 && x.b%6==0 && x.v[1]==3) {
        if(x.b>12 && t.run%3==0) {
            ++t.special4;
            if(x.mask==3) ++t.specials4;
        }
        ++t.allhelpers;
        if (x.mask==3) ++t.halfhelpers;
    }
    if (mixprime && x.b==2*mixprime) ++t.mixtens;
    if (twentyten && x.b==10) ++t.mixtens;
    if (mixprime && x.b>2*mixprime && x.b%4==2 && x.b%mixprime==0 &&
        bits(x.mask)==2 && t.run%(2*(mixprime-1))==0) { t.mixready+=2*(mixprime-1); t.mixmax=x.b; }
    if (twentyten && x.b>=40 && x.b%5==0 && x.b%7!=0) ++t.aux5;
    if ((twentyten || mixprime) && x.b>6 && x.b%6==0 && x.v[1]==3) ++t.helperM;
    t.twelve += x.b == 12;
    t.eighteen += x.b == 18;
    if (x.b >= 18 && x.b % 12 == 6 && t.run % 2 == 0 &&
        (p[1]!=3 || star[1]>3 || x.b%18==0)) {
        if (!(spare5 && x.b % 5 == 0) && !(spare7 && x.b % 7 == 0))
            ++t.pairs;
        if (x.mask == 3) ++t.cpairs;
    }
    if(x.b%36==18 && t.run%4==0) ++t.foursix4;
    t.even2 += x.b % 4 == 2 && x.b > 6;
    if (x.b % 4 == 0 && x.b > 4) {
        ++t.fourhits;
        if (bits(x.mask) > 1) ++t.smallhits;
    }
    if (gramplus && x.b<triple_min && x.v[0]>=t.mx[0] && !(t.large&1)) {
        if (x.v[0]>K/2) t.large|=1;
        else raise_part(t,0,2*x.v[0]);
    }
    t.left -= x.wt;
    if (t.left <= 0) return false;
    if (x.active) t.active += x.wt;
    for (size_t g = 0; g < Q.size(); ++g) t.used[g] += x.can[g];
    for (int i = 0; i < k; ++i) {
        if (!i && p[1]==3 && k==5 && m==6 && p[2]==5 && p[3]==7 && p[4]==13 &&
            (sparse&4) && j[3]==1 && j[4]==1 && r<=74) {
            if (x.mask==4 && (!t.pstart[2] || t.pstart[2]==x.b) && t.run>15)
                return false;
        }
        if ((sparse>>i & 1) && x.v[i] > 1) {
            if ((fresh5 || low57 || short4 || exact_six) && t.lead_count[i]) {
                int count=t.lead_count[i], c=(count+p[i]-1)/p[i];
                int64_t D=t.pstart[i];
                if (x.v[i]>D*D/p[i]) {
                    if (c>=p[i]-1) return false;
                    t.lead_required[i]=max(t.lead_required[i], count+(p[i]-1)*(lead5 && i==2 ? 2:1));
                    if (D*D>K/p[i]) t.large|=1<<i;
                    else raise_part(t,i,int(D*D*p[i]));
                }
            }
            if ((exact_six>>i&1) && t.pstart[i]) {
                int64_t b=t.pstart[i];
                if(x.b==b && t.run>digit[i]*p[i])return false;
                if(t.lead_count[i]==p[i]*digit[i] && x.v[i]>b*b/p[i])return false;
            }
            if (single711 && t.pstart[i]) {
                int64_t b=t.pstart[i];
                if ((x.b==b && t.run>21) || x.v[i]>b*b/p[i]) return false;
            }
            if (paired511 && t.pstart[i]) {
                int64_t b=t.pstart[i];
                if ((x.b==b && t.run>(i==2?10:11)) || x.v[i]>b*b/p[i]) return false;
            }
            if ((mustsingle>>i & 1) && t.pstart[i]) {
                int64_t b=t.pstart[i];
                if ((x.b==b && t.run>p[i]) || x.v[i]>b*b/p[i]) return false;
            }
            if (!t.pstart[i] && bits(x.mask) > 1) return false;
            if (t.pstart[i] && x.v[i] < t.pstart[i]) return false;
            if (!t.pstart[i]) {
                if (x.b > K/(x.b/p[i])) t.large |= 1<<i;
                else raise_part(t, i, x.b*(x.b/p[i]));
            }
        }
        int part = x.v[i];
        // The final exponent of each sparse prime is odd.
        if ((sparse>>i & 1) && part > t.mx[i]) {
            int exponent = 0;
            for (int u = part; u > 1; u /= p[i]) ++exponent;
            if (exponent % 2 == 0) {
                if (part > K/p[i]) t.large |= 1<<i;
                else part *= p[i];
            }
        }
        if(i==0 && sparse713 && (r==76 || wide4) && m==4 && t.pstart[3]) {
            int d=0;for(int y=t.pstart[3];y>1;y/=7)++d;
            int goal=(122-2*d)%12,need=max(part,t.mx[i]);
            int v=0;for(int y=need;y>1;y/=2)++v;
            while(v%12!=goal) {
                if(need>K/2) {t.large|=1; break;}
                need*=2;++v;
            }
            part=max(part,need);
        }
        if(i<2 && narrow5 && digit[2]==1 && t.pstart[2]) {
            int d=0;for(int y=t.pstart[2];y>1;y/=5)++d;
            int goal=(i?(126-2*d):(2*d-2))%12;
            int need=max(part,t.mx[i]);
            int v=0;for(int y=need;y>1;y/=p[i])++v;
            while(v%12!=goal) {
                if(need>K/p[i]) {t.large|=1<<i;break;}
                need*=p[i];++v;
            }
            part=max(part,need);
        }
        if(i<2 && crt6) {
            int step=stage4[i],goal=rem4[i];
            auto first=[&](int a) {
                int d=-1; for (int z=t.pstart[a]; z>1; z/=p[a]) ++d; return d;
            };
            int h=first(crt6>=6?3:2), w=first(crt6==1?3:4);
            auto congr=[&](int a,int m) {step=m;goal=(1200+a)%m;};
            if(i==0) {
                if(crt6==1 && h>=0 && w>=0) congr(2*h-2*w,12);
                if((crt6==2 || crt6==3) && h>=0) congr(2*h+4*(j[3]-1),12);
                if((crt6==4 || crt6==5) && h>=0 && w>=0) congr(2*h+2*w+2,4);
                if(crt6==6 && w>=0) congr(2*w+2,4);
                if(crt6==7 && h>=0) congr(2*h+2,4);
                if(crt6==8 && h>=0) congr(6*h+6,12);
            } else if(h>=0) {
                if(crt6==1) {
                    if(w>=0) congr(-2*h+4*w+4,12);
                    else congr(2*h,4);
                }
                if(crt6==2 || crt6==3) {
                    if(w>=0) congr(-2*h+6*w+4*(2-j[3]),12);
                    else congr(-2*h+4*(2-j[3]),6);
                }
                if(4<=crt6 && crt6<=6) {
                    if(w>=0) congr(2*h+4*w+4,8);
                    else congr(2*h,4);
                }
                if(crt6==7 && w>=0) congr(2*h+2*w+3,4);
                if(crt6==8) congr(4*h+3,6);
            }
            part=max(part,t.mx[i]);
            int v=0;
            for(int q=part;q>1;q/=p[i]) ++v;
            while(v%step!=goal) {
                if(part>K/p[i]) {t.large|=1<<i;break;}
                part*=p[i];++v;
            }
        } else if(i<2 && stage4[i]>1 && part>t.mx[i]) {
            int v=0;
            for(int q=part;q>1;q/=p[i]) ++v;
            while(v%stage4[i]!=rem4[i]) {
                if(part>K/p[i]) {t.large|=1<<i;break;}
                part*=p[i];++v;
            }
        }
        raise_part(t, i, part);
        if (i == 0 && x.v[0] == t.mx[0] && x.mask == 1) ++t.nonodd;
        if (!(t.large>>i & 1) && x.v[i] == t.mx[i]) {
            ++t.at[i];
            if (narrow3 && !i && t.at[0]>15) return false;
            if (three5 && !i && t.mx[0]==three5cap && t.at[0]>15) return false;
            if (smalliso && !i && t.at[0]>(lows[0]==2?15:7)) return false;
            t.om[i] |= x.mask;
            t.hit[i] += x.b % 4 == 0;
            t.coom[i] += x.v[0] == t.mx[0];
        }
        if ((isolated>>i & 1) && !j[i] && x.v[i] > 1) {
            if (bits(x.mask) == 1) {
                t.pure[i] += x.wt;
                if (t.run >= (p[i]-1)*(lead5 && i==2 ? 2:1) &&
                    (i!=stripe || (t.pstart[i] && t.pstart[i]!=x.b) || t.run>=2*p[i]))
                    t.pbest[i] = x.b;
                if (!t.pstart[i]) t.pstart[i] = x.b;
                if (low57 && i==2 && t.pstart[i]==x.b &&
                    t.run>(m==3 || (m==2 && r==78) ? 15:10)) return false;
                if ((fresh5 || short4) && (sparse>>i & 1) && t.pstart[i]==x.b && t.run>p[i]*(p[i]-1)) return false;
            } else {
                t.cmix[i] += x.cost[i];
                if (sparse>>i & 1) {
                    Int first=t.pstart[i];
                    if((exact_six>>i&1) && t.lead_count[i]==p[i]*digit[i] && t.cmix[i]>=p[i]*digit[i]*(scale/(first*first))) return false;
                    if (single711 && t.cmix[i]>=21*(scale/(first*first))) return false;
                    if (paired511 && t.cmix[i]>=(i==2?10:11)*(scale/(first*first))) return false;
                    if (t.cmix[i] >= ((mustsingle>>i & 1) ? p[i] : p[i]*p[i]-1)*(scale/(first*first))) return false;
                }
            }
        }
        if ((fresh5 || low57 || short4 || exact_six) && t.lead_count[i] && x.v[i]>1) {
            int pp=p[i], c=(t.lead_count[i]+pp-1)/pp;
            Int F=t.pstart[i];
            if (pp*(t.pure[i]+t.cmix[i])>=2*(pp*pp*c+pp-1-c)*(scale/(F*F))) return false;
        }
        if (!j[i] || fixed || !x.a[i]) continue;
        if (trio && p[i] == 5 && t.prev == x.b) return false;
        if ((joined || low57 || twin7 || both || six711 || (rare && k == 4) || (k == 4 && m >= 3 && p[1] == 3 && p[2] == 5 && p[3] == 7)) && p[i] == 7 && j[i] == 1 && abs(x.a[i]) != 1)
            return false;
        ++t.seen[i];
        if (p[i] == 7 && j[i] == 2) {
            if (abs(x.a[i]) == 1) {
                if (t.dup7 && t.dup7 != x.b) return false;
                t.dup7 = x.b;
                if (++t.freq1 > 2) return false;
            } else if (abs(x.a[i]) == 2) {
                if (t.fixed7 == x.b) return false;
                t.fixed7 = x.b;
                if (++t.freq2 > 2) return false;
            } else return false;
        }
        t.rem[i] -= x.a[i]*x.a[i];
        if (t.rem[i] < 0) return false;
        t.num[i] += t.prev != x.b;
        t.s[i] += L/x.b*x.a[i];
        for (int w = 0; w < i; ++w) if (j[w]) {
            t.pt[i][w] -= x.a[i]*x.a[w];
            if (t.pt[i][w]*t.pt[i][w] > t.rem[i]*t.rem[w]) return false;
        }
    }
    if (!fixed && (x.b % 5 == 0 || x.b % 7 == 0)) ++t.un57;
    t.prev = x.b;
    return true;
}

// Prepare disjoint activity requirements. If only one edge contains
// the odd endpoint of a dyadic edge, use the entire p-active fiber.
// For 3p with p=5,7 use the independent 3-neutral and p-neutral costs.
void candidates(int i, int b, vector<int>& list) {
    if (i == k) {
        if (b >= 6) list.push_back(b);
        return;
    }
    while (true) {
        candidates(i+1,b,list);
        if (b > K/p[i] || (j[i] && b%p[i] == 0)) return;
        b *= p[i];
    }
}

bool prepare(State& t) {
    Q.clear();
    B.clear();
    floors.clear();
    for (int g = 0; g < nq; ++g) {
        int e = edges[g], component = e;
        for (int pass = 0; pass < k; ++pass)
            for (int v = 0; v < nq; ++v)
                if (edges[v] & component) component |= edges[v];
        int i = 31-__builtin_clz(e);
        int incidence = 0;
        for (int z = 0; z < nq; ++z) incidence += (edges[z]>>i) & 1;
        if (e & 1) {
            if (incidence == 1) Q.push_back({e, e, 4*(p[i]-1)});
            else Q.push_back({e, component, p[i]-1});
        } else {
            assert(p[1] == 3 && (e & 2) && (p[i] == 5 || p[i] == 7));
            if (incidence == 1) {
                Q.push_back({e, e, 9*(p[i]-1)});
                continue;
            }
            int count = p[i] == 5 ? 18 : 22;
            int n = 3*(p[i]-1);
            Q.push_back({e, incidence == 1 ? e : component, n});
            Q.push_back({e, component, count-n});
        }
    }
    for (int i = 1; i < k; ++i) if ((isolated>>i & 1) && !j[i]) {
        int c = (dense>>i & 1) ? p[i] : digit[i];
        int quota=(p[i]-1)*c+((sparse>>i)&1);
        if (i==stripe && i==2 && !dual) quota=max(quota,(shortfive || (m==6 && p[4]==13)) ? 9:10);
        if (i==stripe && i==4) quota=max(quota,22);
        if (paired511 && i==2) quota=max(quota,10);
        if (single711 && i==3) quota=max(quota,21);
        Q.push_back({1<<i, 1<<i, quota});
    }
    // The last np entries are used for lookup only, not charged twice.
    for (int i = 0; i < k; ++i) if (j[i]) Q.push_back({1<<i, all, 0});
    assert(Q.size() <= Tmax);

    L = 1;
    for (int i = 0; i < k; ++i) {
        int w = p[i];
        if (!j[i]) while (w <= K/p[i]) w *= p[i];
        int pw = p[i];
        for (int a = 1; a < lows[i]; ++a) {
            if (pw > K/p[i]) {
                t.large |= 1<<i;
                break;
            }
            pw *= p[i];
        }
        // Retain the small unconditional bounds even at coarse cutoffs.
        if (sparse>>i & 1) pw = max(pw, p[i]*p[i]*p[i]);
        t.mx[i] = pw;
        definite[i]=1;
        for(int a=0;a<lows[i];++a) {
            if(definite[i]>300000001/p[i]) {definite[i]=300000001;break;}
            definite[i]*=p[i];
        }
#ifndef WIDE
        assert(L <= ((Int(1)<<59)-1)/max(w, pw));
#endif
        L *= max(w, pw);
        t.lower *= pw;
        if (j[i]) {
            t.rem[i] = j[i]*(p[i]-j[i]);
            assert(t.rem[i] <= MaxR);
            for (int h = 0; h < i; ++h) t.pt[i][h] = -j[i]*j[h];
        }
    }
    assert(L % 8 == 0 && L % t.lower == 0);
    scale = L*L;
    t.left = scale;
    Int limit = Int(K+1)*(K+1);
    tail = (scale+limit-1)/limit;

    off = 0;
    for (int i = 0; i < k; ++i) if (j[i] || i == 0) {
        Entry x;
        bool valid = make(x, i == 0 ? 4 : p[i], true);
        assert(valid);
        int count = i == 0 ? m : p[i]*j[i];
        for (int h = 0; h < count; ++h) {
            if (!add(t, x, true)) return false;
            assert(off < r-1);
            seq[off++] = x.b;
        }
        if (j[i]) t.active += (scale/p[i]/2)*j[i];
    }
    vector<int> denominators;
    candidates(0,1,denominators);
    sort(denominators.begin(),denominators.end());
    for (int b : denominators) {
        Entry x;
        if (make(x, b)) B.push_back(x);
    }
    // floors[z][g] is the greatest possible weight at or after z
    // for a label serving requirement g, allowing the infinite tail.
    floors.resize(B.size()+1);
    floors.back().fill(tail);
    if (advanced) for (int g=0;g<int(Q.size())-np;++g)
        if (bits(Q[g].mask)==1) {
            int i=__builtin_ctz(Q[g].mask);
            Int b=p[i];
            while(b<=K)b*=p[i];
            floors.back()[g]=(scale+b*b-1)/(b*b);
        }
    for (int z = int(B.size())-1; z >= 0; --z) {
        floors[z] = floors[z+1];
        for (size_t g = 0; g < Q.size(); ++g)
            if (B[z].can[g]) floors[z][g] = B[z].wt;
    }
    if(((r==78 && low57 && m==2) || ((r==76 || wide4) && m==4 && k>=5) || ((r==77 || r==78) && (gramplus || (m==4 && k==4)))) && p[1]==3 && pooled && lone23) {
        floors4.resize(B.size()+1);
        floors4.back().fill(K+1);
        int64_t hi=12;while(hi<=K)hi*=2;
        floors4.back()[2]=int(hi);
        for(int z=int(B.size())-1;z>=0;--z) {
            auto x=B[z]; int b=x.b;
            floors4[z]=floors4[z+1];
            if(b%36==18) {
                bool cp=true;
                for(int u=0;u<np;++u) {
                    int i=J[u];
                    if(!x.a[i])continue;
                    if((j[i]==2 && p[i]==7) || 2*x.a[i]*x.a[i]>j[i]*(p[i]-j[i])-1)cp=false;
                }
                if(cp) floors4[z][0]=b;
            }
            if(b>6 && b%6==0 && b%9!=0) {
                floors4[z][1]=b;
                if(x.mask==3)floors4[z][2]=b;
            }
            if(b>6 && b%6==0)floors4[z][3]=b;
            if(b%4==0 && x.v[1]>=9)floors4[z][4]=b;
        }
    }
    t.prev = 0;
    return true;
}

bool gauss_possible(const State& t) {
    if (2*(t.active+t.left)+(L/t.lower)*L < scale) return false;
    Int w = L/t.gbase;
    if (t.left+(L/t.lower)*L >= w*w) return true;
    for (int i = 0; i < k; ++i) {
        if (t.gcnt[i] == 1) return false;
        if (t.extra[i] == (1<<i) && t.gcnt[i] % p[i]) return false;
    }
    return true;
}

// Does the entire residual weight represent the vacuum? No prime
// power can be missing from lower at an actual solution, because of
// the required omissions of each prime among the nonunit degrees.
bool possible_leaf(const State& t, int sign, int d) {
    // Nonunit degrees have at least two distinct prime factors.
    for (int a = 0; a < d; ++a) {
        int count = 0;
        for (int i = 0; i < k; ++i) count += (seq[a] % t.mx[i]) != 0;
        if (count < 2) return false;
    }
    for (int g = 0; g < nq; ++g) if (edges[g] & 1) {
        int i = __builtin_ctz(edges[g]^1), met = 0;
        for (int u = 0; u < d; ++u) met += seq[u] % (2*p[i]) == 0;
        if (met < 4*(p[i]-1)) return false;
    }
    if (smallmix && (r==75 ? (t.six<10 || t.six==11 || t.six>(j[2]==1?16:18)) : (t.six<12 || t.six>18 || t.six%2))) return false;
    if ((narrow3 || three5) && t.at[0]<7) return false;
    if (twin7 && (t.at[0]!=7 || t.mx[0]<16 || !t.coom[1] || !t.coom[2] || !t.coom[3])) return false;
    if (narrow3 && lows[0]==3 && t.nonodd>8 && t.at[0]<15) return false;
    if (smalliso && t.at[0]!=(lows[0]==2?15:7)) return false;
    if (m >= 5 && (k <= 5 || splitk6) && t.at[0] != (rare ? 3 : 7)) return false;
    if (rare) {
        // Test the three simultaneous exact equations on the odd degrees.
        Int a[3], vac = L/t.lower;
        int n = 0;
        for (int u = 0; u < d; ++u) if (seq[u] % t.mx[0] == 0) a[n++] = L/seq[u];
        assert(n == 3);
        bool pass = false;
        for (int pattern = 0; pattern < 8; ++pattern) {
            Int h = vac;
            for (int i = 0; i < 3; ++i) h += (pattern>>i & 1) ? a[i] : -a[i];
            bool ok = true;
            for (int i = 0; i < 3; ++i) {
                Int target = absz(2*((pattern>>i & 1) ? a[i] : -a[i])-h);
                bool found = false;
                for (int u = 0; u < d; ++u) {
                    int b = seq[u];
                    if (b % 4 == 0 && b >= 3*t.mx[0] && b % t.mx[0] &&
                        2*(L/b) == target) found = true;
                }
                if (!found) ok = false;
            }
            if (ok) pass = true;
        }
        if (!pass) return false;
    }
    if (mixprime && min(t.mixtens,t.mixready)<2*(mixprime-1)) return false;
    if (twentyten && t.mixtens<20) return false;
    // The proper nonunit positions in any index-one packet
    // are fixed by local inertia. Their pairwise gcd exceeds p/2.
    for (int i=2;i<k;++i) if (j[i]==1) {
        for(int u=off;u<d;++u) if (seq[u]%p[i]==0)
            for(int v=off;v<u;++v) if(seq[v]%p[i]==0) {
                int64_t multiple=int64_t(seq[u]/gcd(seq[u],seq[v]))*seq[v];
                if(t.lower<Int((p[i]+1)/2)*multiple) return false;
            }
    }
    int triple = 3*(t.six%2);
    if (t.eighteen < triple ||
        t.pairs-t.eighteen/2+(t.eighteen-triple)/2 < t.six/2) return false;
    for (int i = 0; i < k; ++i) {
        if (t.om[i] != all || t.at[i] < 2 || t.rem[i]) return false;
        if (p[i] == 2 && t.at[i] % 4 != 3) return false;
        if (p[i] == 3 && t.at[i] % 3 != 2) return false;
        if ((m > 1 || (m && t.mx[0] > 4)) && !t.hit[i]) return false;
        if (j[i] && (narrow((t.lower/p[i]) % p[i])*j[i]+sign) % p[i]) return false;
    }
    for (int g = 0; g < int(Q.size())-np; ++g)
        if (t.used[g] < Q[g].quota) return false;
    return true;
}

struct FourBounds {
    int even = 0;        // remaining even denominators greater than 6
    int odd = 0;         // remaining odd degrees outside the fours
    int small_odd = 0;
    int extra = 0;       // remaining extra hits
    int small = 0;       // remaining small extra hits
    int high = 0;        // among these, those with b >= 3 M_2
    int paired = 0;      // required odd-prime omissions in four-prime case
    int triples[N] = {}; // specific missing odd positions per prime
};

FourBounds four_bounds(const State& t, int d) {
    FourBounds u;
    // A six requires at least one further position in a dyadic
    // nonprincipal block. The bound below allows two free positions.
    int total = m == 0 ? 0 : m == 1 ? 2 : 3;
    if ((k == 4 || k == 5 || splitk6) && m >= 5) total = rare ? 6 : 7;
    if (k >= 6 && !splitk6 && m >= 5) total = m >= 7 ? 7 : 6;
    int demand = max(0, t.six-(m ? 2 : 0));
    int credit = max(0, total+2*demand-t.fourhits-2*t.even2);
    u.even = max(total+demand-t.fourhits-t.even2, (credit+1)/2);
    if (!m) return u;

    // Compare two possibilities: the current lower 2-part is final,
    // or it increases (all the full-height positions are then new).
    int old = t.mx[0], cnt = t.at[0];
    int low = (!rare && (k <= 5 || splitk6) && m >= 5) ? 7 : 3;
    int min_odd = old > 4 ? low : (m > 4 ? 15 : (m == 1 ? 3 : 7));
    u.odd = min(low, max(min_odd-cnt, 3-cnt%4));
    if (narrow3 || three5) u.odd=max(7-cnt,3-cnt%4);
    if (narrow3 && lows[0]==3 && t.nonodd>8) u.odd=max(u.odd,15-cnt);
    if (smalliso) u.odd = (lows[0]==2?15:7)-cnt;
    if (m >= 5 && (k <= 5 || splitk6)) {
        int target = old == 4 ? 15 : rare ? 3 : 7;
        int require = old == 4 ? 2 : rare ? 3 : old >= 16 ? (m >= 6 ? 6 : 5) : 2;
        int future = rare ? 3 : 7;
        int require_future = rare ? 3 : old >= 8 ? (m >= 6 ? 6 : 5) : 2;
        if (!rare && m == 6) require = require_future = 7;
        int plain = max(t.nonodd, cnt-accumulate(t.coom+1, t.coom+k, 0));
        if ((rare && old == 4) || cnt > target || plain > target-require) {
            u.odd = future;
            u.small_odd = require_future;
        } else {
            u.odd = min(future, target-cnt);
            u.small_odd = min(require_future, max(0, require-cnt+plain));
        }
    }
    u.small = !t.smallhits;
    if (focus) {
        u.small=max(u.small, 3-accumulate(t.hit+1,t.hit+k,0));
        u.small_odd=max(gramplus ? u.small_odd:0, 2-accumulate(t.coom+1,t.coom+k,0));
        u.odd=max(u.odd, u.small_odd);
    }
    if (m >= 5 && !rare) {
        u.extra = max(0, total-t.fourhits);
        u.small = max(u.small, ((k == 6 && m == 6) ? 5 : 2)-t.smallhits);
    }
    if (k == 4 && (m > 1 || old > 4)) {
        for (int i = 1; i < k; ++i)
            u.paired += max(0, (rare ? 2 : 1)-t.hit[i]);
        u.small = max(u.small, u.paired);
    }
    if (rare) {
        int height = (t.large & 1) ? K+1 : old;
        int cnt_high = 0, good[N] = {};
        for (int z = 0; z < d; ++z) {
            if (seq[z] % 4 || seq[z] < 3*height) continue;
            bool qualifying = false;
            for (int i = 1; i < k; ++i) {
                if (!(t.large>>i & 1) && seq[z] % t.mx[i] == 0) {
                    ++good[i];
                    qualifying = true;
                }
            }
            cnt_high += qualifying;
        }
        u.high = max(0, 6-cnt_high);
        if (k == 4) {
            int needed = 0;
            for (int i = 1; i < k; ++i) needed += max(0, 2-good[i]);
            u.paired = max(u.paired, needed);
            u.high = max(u.high, needed);
        }
        u.small = max(u.small, u.high);
    }

    if (k == 4 && (m == 4 || m == 5) && old >= 16) {
        int due = 0;
        for (int i = 1; i < 4; ++i) {
            u.triples[i] = (t.large & (1|(1<<i))) || !t.coom[i];
            due += u.triples[i];
        }
        u.odd = max(u.odd, due);
        u.small_odd = max(u.small_odd, due);
    }

    // In the 1,3,3 test, minimize over which omission can be single.
    if (k == 4 && m == 6 && !rare) {
        int singleton = 0;
        for (int i = 1; i < 4; ++i)
            if ((p[i] == 5 && j[i]) || (p[i] == 7 && j[i] == 2)) singleton = i;
        int full = 7;
        for (int i = 1; i < 4; ++i) u.triples[i] = 3;
        for (int single = 1; single < 4; ++single) {
            if (singleton && singleton != single) continue;
            int required = 0;
            for (int i = 1; i < 4; ++i) {
                int n = t.large & (1|(1<<i)) ? 0 : t.coom[i];
                int val = max(0, (i == single ? 1 : 3)-n);
                required += val;
                u.triples[i] = min(u.triples[i], val);
            }
            full = min(full, required);
        }
        u.small = max(u.small, full);
        u.odd = max(u.odd, full);
    }
    if (twin7) {
        u.odd = (cnt>7 ? 7 : 7-cnt);
        int due=0;
        for (int i=1; i<4; ++i) {
            u.triples[i]=cnt>7 || (t.large & (1|(1<<i))) || !t.coom[i];
            due+=u.triples[i];
        }
        u.odd=max(u.odd,due);
        u.small_odd=max(u.small_odd,due);
    }
    u.small = max(u.small, u.small_odd);
    u.extra = max({u.extra, u.small, u.odd});
    return u;
}

void search(const State& t, int d, int start) {
    ++visits;
    int h = r-1-d;    // available nonunit slots
    Int q = L/t.lower, vac = q*q;
    if (!gauss_possible(t)) return;
    for (int i = 0; i < k; ++i)
        if (t.cmix[i]*(p[i]-1) >= (p[i]+1)*(t.pure[i]+t.left)) return;

    // Check the residual signed equations. A completed equation
    // determines the vacuum denominator M and the common sign.
    Int exact = exjob && !t.large ? t.lower : 0;
    int sign = 0, req[N] = {}, need57 = 0, seven_extra=0;
    bool j5 = false;
    int j7 = 0;
    for (int a = 0; a < np; ++a) {
        int i = J[a], rem = t.rem[i];
        if (p[i] == 5) j5 = true;
        if (p[i] == 7) j7 = j[i];
        if (t.s[i]*t.s[i] > t.left*(rem+j[i]*j[i])) return;
        if (rem == 0) {
            if (!t.s[i] || t.num[i] < 3) return;
            Int y = absz(t.s[i]);
            int sg = t.s[i] < 0 ? -1 : 1;
            if (sign && sign != sg) return;
            sign = sg;
            if ((L*j[i]) % y != 0) return;
            Int ex = L*j[i]/y;
            if (ex % t.lower != 0 || ex < 6*t.prev || ex > L) return;
            if (exact && exact != ex) return;
            exact = ex;
        } else {
            int b = start == int(B.size()) ? K+1 : B[start].b;
            int c = packet_l1(t, i);
            if (absz(t.s[i]) > c*(L/b+1)+j[i]*q) return;
            bool one_group = rem == 1 || (p[i] == 7 && j[i] == 2 &&
                ((t.freq1 == 2 && t.freq2 == 1) || (t.freq1 == 0 && t.freq2 == 2)));
            Int y = absz(t.s[i]), error = j[i]*q;
            if (one_group && y > error) {
                // All outstanding terms have the same denominator.
                Int lo = most(Int(b), (c*L+y+error-1)/(y+error));
                Int hi = c*L/(y-error);
                if ((lo+p[i]-1)/p[i] > hi/p[i]) return;
            }
            req[a] = max(p[i] == 5 || ((joined || low57 || both || six711 || (rare && k == 4) || (k == 4 && m >= 3 && p[1] == 3 && p[2] == 5 && p[3] == 7)) && p[i] == 7 && j[i] == 1)
                       ? rem : SQR[rem], 3-t.num[i]);
            if (p[i] == 7 && j[i] == 2) req[a] = max(req[a], 4-t.seen[i]);
        }
    }
    if (exact) {
        if (t.large || L % exact != 0) return;
        vac = (L/exact)*(L/exact);
        if (t.left < vac || (t.left == vac && t.lower != exact)) return;
    }
    if (t.left == q*q && !t.large && possible_leaf(t, sign, d)) ++complete;
    if (!h || (exact && t.left <= vac)) return;

    // Even if a prime power grows later, the deficit computed from
    // the current power is a lower bound. Count missing omissions.
    int missing[N] = {}, need[N] = {}, msum = 0;
    bool need_four = m > 1 || (m && t.mx[0] > 4);
    for (int i = 0; i < k; ++i) {
        int want = (p[i] == 2 || p[i] == 5) ? 3 : 2;
        int deficit = max(0, want-t.at[i]);
        if (p[i] == 2) deficit = 3-t.at[i]%4;
        if (p[i] == 3) deficit = 2-t.at[i]%3;
        missing[i] = all ^ t.om[i];
        if (missing[i] || (need_four && !t.hit[i])) deficit = max(deficit, 1);
        if (t.large>>i & 1) deficit = max(deficit, want);
        if (deficit > h) return;
        need[i] = deficit;
        msum += deficit;
    }
    if (msum > h*(k-2)) return;
    FourBounds f = four_bounds(t, d);
    bool promote = gramplus && (k<=5 || splitk6) && !(t.large&1) &&
        (t.at[0]>(rare ? 3:7) || t.nonodd ||
         t.at[0]>accumulate(t.coom+1,t.coom+k,0));
    bool highpair = (r!=78 || (exact_six && digit[2]<=2)) && gramplus && nq==1 && edges[0]==3 && !exjob && k==5 && p[2]==5 && p[3]==7 && p[4]==13 &&
        sparse==20 && (j[3]==1 || j[3]==2) && lone23;
    int minpair=4;
    if (highpair) {
        // An odd power 5^(2u+1) gives alpha == 2u mod 12 when j7=1.
        int step=2, residue=0;
        if (j[3]==1 && digit[2]==1 && t.pstart[2]) {
            int d=0;
            for(int b=t.pstart[2]; b>1; b/=5) ++d;
            step=12; residue=(2*d-2)%12;
        }
        minpair=max(4,lows[0]);
        while (minpair<29 && ((1<<minpair)<t.mx[0] || minpair%step!=residue ||
               (promote && (1<<minpair)==t.mx[0]))) ++minpair;
        if ((1<<min(29,minpair))>t.mx[0] && !(t.large&1)) promote=true;
    }
    if (promote) {
        f.small_odd=f.odd=rare ? 3:7;
        f.small=max(f.small,f.odd);
        f.extra=max(f.extra,f.small);
    }
    int large_hits = 0, high_dyadic = 0, level = 0;
    int half4=0, halfbound=0;
    int twopart = t.large & 1 ? K+1 : t.mx[0];
    if (promote) twopart*=2;
    if (stronger) {
        twopart=max(twopart,definite[0]);
        if (highpair) twopart=max(twopart,1<<min(29,minpair));
        int tall = 0, hit = 0, both = 0;
        level=1;
        while (int64_t(level)*level<=twopart) level*=2;
        if (gramplus) level=max(level,1<<min(29,lows[0]/2+1));
        high_dyadic = m==6 && lone23 && twopart >= 16 && !t.at[0];
        if (highpair || crt6 || (exact_six && stage4[0]%2==0 && rem4[0]%2==0 && twopart>=16)) high_dyadic=2;
        else if (gramplus && lone23 && twopart>=16) high_dyadic=1;
        for (int i=off;i<d;++i) {
            int a=seq[i];
            if (a%4) continue;
            if (a>=twopart) ++tall;
            if (high_dyadic && a%level==0 && !(maskof(a) & ~3))
                --high_dyadic;
            bool full=false;
            for (int j=1; j<k; ++j)
                full |= !(t.large>>j & 1) && (a%t.mx[j]==0);
            hit+=full;
            both+=full && a%twopart==0;
        }
        large_hits=max(0,(m==6 ? 6:3)-tall);
        if((r==76 || wide4) && m==4 && k>=5 && twopart>=16) {
            half4=4;
            halfbound=max(twopart/2,1<<min(29,lows[0]-1));
            for(int i=off;i<d;++i)
                if(seq[i]%4==0 && seq[i]>=halfbound)--half4;
            half4=max(0,half4);
        }
        f.small_odd=max(f.small_odd,2-both);
        f.odd=max(f.odd,f.small_odd);
        f.small=max({f.small,f.small_odd,3-hit});
        f.extra=max({f.extra,large_hits,f.odd,f.small});
    }
    if (f.even > h || f.extra > h) return;

    // Distinct additional inactive positions. In four primes a joint
    // omission of two specified primes cannot serve another pair.
    if (j5 && j7) need57 = max(0, (both ? 9 : six711 ? 7 : (j7 == 1 ? 5 : 6))-t.un57);
    if ((fresh5 || bundle6) && j5 && j7==2 && (t.outside5>=3 || (t.joint57 && t.joint57!=t.dup7)))
        need57=max(need57,7-t.un57);
    int inactive = max(need57, f.extra);
    int missing_pairs = 0, further = 0;
    int even_proper = 0, extra_proper = 0;
    for (int a = 0; a < np; ++a) {
        int i = J[a];
        req[a] = max(req[a], need[i]);
        if (p[i]==7 && j[i]==2) seven_extra=4-t.seen[i];
        if (fresh5 || joined || bundle6) req[a]=max(req[a], hminimum[i]-t.seen[i]);
        if (k == 4) {
            int distinct = 0, even = 0;
            for (int u = 0; u < k; ++u) if (u != i) {
                if ((missing[i]>>u & 1) && (!j[u] || i < u)) ++missing_pairs;
                bool hit = false;
                if (!(t.large>>u & 1)) {
                    for (int pos = 0; pos < d; ++pos)
                        if (seq[pos] % p[i] == 0 && seq[pos] % t.mx[u] == 0) hit = true;
                }
                if (!hit) {
                    ++distinct;
                    if (u > 0) ++even;
                }
            }
            if (distinct > t.rem[i]) return;
            req[a] = max(req[a], distinct);
            int cap = p[i] == 5 ? 1 : p[i] == 7 ? (j[i] == 1 ? 3 : 2) : r;
            inactive = max({inactive, f.odd+even, req[a]+max(0, f.odd-cap)});
            if (rare) inactive = max(inactive, f.paired+max(even, req[a]-2));
        }
        if (k == 5) {
            if (rare) {
                if (p[i] == 7 && j[i] == 2)
                    inactive = max(inactive, f.extra+2-t.freq1);
                if (j[i] == 1 && !t.hit[i] && t.rem[i] < 2) return;
            }
            if (p[i] == 5) inactive = max(inactive, t.rem[i]+max(0, f.odd-(both ? 1 : 3)));
            if (!rare && m == 6 && p[i] == 7 && j[i] == 2)
                inactive = max(inactive, 4-t.seen[i]+max(0, f.odd-1));
            if (j[i] == 1 && t.rem[i] == p[i]-1)
                inactive = max(inactive, f.odd+1);
        }
        if (p[i] == 5 && spare5)
            even_proper = max(even_proper, 3-t.seen[i]);
        if (p[i] == 7 && spare7) {
            if (k == 4) even_proper = max(even_proper, 2-t.seen[i]);
            if (!rare && m == 6 && k <= 5)
                even_proper = max(even_proper, 3-t.seen[i]);
            if (rare && k == 5) extra_proper = max(0, 2-t.freq1);
        }
        if (j[i] % 2 && !t.seen[i]) further = 1;
        inactive = max(inactive, req[a]);
    }
    further = max(further, even_proper);
    inactive = max(inactive, missing_pairs);
    if (rare && k == 4 && j7 == 1) {
        int remaining = 0;
        for (int i = 1; i < k; ++i) {
            if (p[i] == 7) remaining += t.rem[i];
            else {
                int met = 0;
                if (!(t.large>>i & 1))
                    for (int a = 0; a < d; ++a) {
                        int x = seq[a];
                        if (x % 4 == 0 && x % t.mx[i] == 0 && x >= 3*t.mx[0]) ++met;
                    }
                remaining += max(0, 2-met);
            }
        }
        inactive = max(inactive, remaining);
    }
    for (int g = 0; g < nq; ++g) if (edges[g] & 1) {
        int i = __builtin_ctz(edges[g]^1), met = 0;
        for (int z = 0; z < int(Q.size())-np; ++z)
            if (Q[z].mask == edges[g]) met = t.used[z];
        if (inactive+4*(p[i]-1)-met > h) return;
    }
    if (inactive > h) return;

    // At least p-1 active labels attain the largest active p-part,
    // whose square exceeds M_p. Every eligible denominator occurs in
    // orbits of size a multiple of (p-1)/2. The last prefix group may
    // be incomplete only if its value is repeated immediately.
    bool repeat = false;
    for (int i = 1; i < k; ++i) if (cover>>i & 1) {
        int required = inactive+p[i]-1-h;
        if (required <= 0) continue;
        int low = t.large>>i & 1 ? K+1 : t.mx[i];
        int threshold = p[i], orbit = (p[i]-1)/2, partial = 0;
        while (int64_t(threshold)*threshold <= low) threshold *= p[i];
        for (int pos = off; pos < d && required > 0; ) {
            int startpos = pos, b = seq[pos++];
            while (pos < d && seq[pos] == b) ++pos;
            if (b % threshold || (maskof(b) & ~star[i])) continue;
            int n = pos-startpos;
            required -= n-n%orbit;
            if (pos == d) partial = n%orbit;
        }
        if (required > partial) return;
        if (required > 0) repeat = true;
    }

    int high3=0, top3=3;
    int inactive11=0, odd11=0, high11=0;
    int64_t power11=0;
    if (loud11 && m==2 && pooled) {
        // Twelve inactive noncompanions. Four are beyond every cutoff.
        odd11=max(4,10-t.at[0]);
        inactive11=max(odd11,12-t.at[0]-t.seen[3]);
        power11=lows[0]>=60?300000001:64;
        high11=1;
        for (int z=off;z<d;++z)
            if (seq[z]%power11==0 && !(maskof(seq[z])&~3))
                high11=0;
    }
    int64_t lowb[12]={};
    if (pooled) {
        auto low = [&](int i) -> int64_t {
            int64_t bound=(t.large>>i & 1) ? K+1 : t.mx[i];
            if (!advanced) return bound;
            bound=max<int64_t>(bound,definite[i]);
            if ((sparse>>i & 1) && t.pstart[i])
                bound=max(bound,min<int64_t>(300000001,int64_t(t.pstart[i])*t.pstart[i]/p[i]));
            return bound;
        };
        while (int64_t(top3)*top3<=low(1)) top3*=3;
        if ((advanced || sparse713 || stripe>=0 || (loud11 && m==2)) && lows[1]>=25) {
            int u=1;
            for (int n=0;n<=min(35,lows[1]);n+=2) u*=3;
            top3=max(top3,u);
        }
        high3=(stage4[1]%2==0 && rem4[1]%2==0 ? 3:2);
        for (int pos=off;pos<d && high3;++pos)
            if (seq[pos]%top3==0 && !(maskof(seq[pos])&~3)) --high3;
        auto reserve = [&](int n,int64_t bound) {
            inactive=max(inactive,n);
            for (int r=0;r<n && r<12;++r) lowb[r]=max(lowb[r],bound);
        };
        int64_t oddmin=low(1);
        for (int i=2;i<k;++i) oddmin=min(oddmin,low(i));
        reserve(need57,20);
        if(low71379) reserve(6,300000001);
        if (sparse713 && k==5 && m==4 && sparse==24) {
            // At least three mixed positions at each single digit.
            for (int i=3;i<5;++i) {
                int rem=3;
                for(int z=off;z<d;++z) if(seq[z]%p[i]==0 && bits(maskof(seq[z]))>1) --rem;
                int64_t D=max(p[i]*p[i],t.pstart[i]);
                reserve(rem,D>100000 ? 300000001:D*(D-1)/(i==3 ? 3:4)+1);
            }
        }
        int high_early=0;
        if ((early || (k==4 && fresh5 && nq==1 && edges[0]==3)) && low(0)>=16) {
            int64_t limit=8;
            while(limit*limit<=low(0)) limit*=2;
            limit=max(limit,int64_t(1)<<min(30,lows[0]/2+1));
            bool seen=false;
            for (int z=off;z<d;++z)
                if(seq[z]%limit==0 && !(maskof(seq[z])&~3)) seen=true;
            if (!seen) {
                reserve(1,limit);
                reserve(need57+1,min<int64_t>(limit,20));
                high_early=int(limit);
            }
        }
        int upper2=0;
        bool single4=(r==76 || wide4) && m==4 && k>=5 && p[1]==3 && lone23;
        int high4=0;
        if ((single4 && twopart>=16) || joint78 || (lowjoint79 && twopart>=16)) {
            high4=1<<min(29,lows[0]/2+1);
            high4=min(300000001,max(level,high4));
            if(lows[0]>=59) high4=300000001;
            upper2=(stage4[0]%2==0 && rem4[0]%2==0 ? 2:1);
            for (int z=off;upper2 && z<d;++z)
                if (!(maskof(seq[z])&~3) && seq[z]%high4==0) --upper2;
            if(!upper2)high4=0;
        }
        if ((bundle6 && lows[0]>=59 && nq==1 && edges[0]==3) || high4) {
            // A highest dyadic position disjoint from all isolated
            // proper sets and both chosen highest ternary positions.
            upper2=max(upper2,1);
            reserve(upper2,high4 ? high4:300000001);
            reserve(need57+upper2,min(20,high4 ? high4:300000001));
            for(int h=0;h<np;++h) {
                int i=J[h],p0=p[i];
                int minimum=p0==7?42:(p0==11?55:(p0==13?52:(p0==17?102:20)));
                if(j[i]==1 || (j[i]==2 && (p0==7 || p0==11)))
                    reserve(req[h]+upper2,min(minimum,high4 ? high4:300000001));
            }
        }
        if (bundle6 || single4 || lowjoint79) for(int i=(narrow5||short4?2:(low71379?3:4));i<k;++i) if (mustsingle>>i & 1) {
            int r=3;
            for(int z=off;z<d;++z) if (seq[z]%p[i]==0 && bits(maskof(seq[z]))>1) --r;
            int64_t D=max(p[i]*p[i],t.pstart[i]);
            if(short4) D=max<int64_t>(D,sparse_floor4[i]);
            int div4= (p[i]==17?5:4);
            if(short4) { div4=2; while(div4*div4<p[i])++div4; }
            int64_t floor4=D>100000 ? 300000001:D*(D-1)/div4+1;
            reserve(r,floor4);
            if (upper2) reserve(r+upper2,min<int64_t>(floor4,high4 ? high4:300000001));
        }
        if ((r==75 || (r==76 || wide4)) && m==4 && k>=5 && p[1]==3 && j[2]==1 && (p[2]==5 || unit71113)) {
            int n=p[2];
            for (int i=3;i<k;++i) if (j[i]%2)
                reserve(n-t.seen[2]-t.seen[i],unit71113 ? 42:20);
        }
        if (middle5) {
            if (lows[1]>=11) {
                reserve(4-t.seen[2],83886080);
                reserve(3-t.seen[2],300000001);
            } else {
                reserve(4-t.seen[2],47185920);
                reserve(3-t.seen[2],70778880);
                reserve(2-t.seen[2],136314880);
                reserve(1-t.seen[2],300000001);
            }
            reserve(7-t.seen[2]-t.seen[4],52);
            reserve(6-t.seen[2]-t.seen[3],55);
            reserve(3-t.seen[2]+f.odd,52);
        }
        if (stronger) reserve(large_hits,twopart);
        if (half4) reserve(half4,halfbound);
        if (low57 && m>=2) {
            // Six signs and disjoint P2 hits omitting three and five.
            reserve(6-t.seen[3]+int(!t.hit[1])+int(!t.hit[2]),36);
            reserve(6-t.seen[3]+int(!t.hit[2]),42);
            if (lows[1]>=121) {
                reserve(7-t.seen[3]+int(!t.hit[2]),42);
                reserve(2,300000001);
            }
        }
        if (joined) {
            // Two Hq positions, on supports {3,7} and {2,7}, lie outside H7.
            int more=0;
            for (int u=0;u<2;++u) {
                bool hit=false;
                for (int v=off;v<d;++v)
                    if (seq[v]%7 && seq[v]%p[3]==0 && seq[v]%low(u)==0) hit=true;
                if (!hit) {
                    ++more;
                    reserve(1,p[3]*low(u));
                }
            }
            reserve(more, p[3]==11 ? 55 : 52);
            reserve(6-t.seen[2]+more,42);
            if (m==2 && !t.hit[1]) reserve(7-t.seen[2]+more,36);
        }
        if (twin7) {
            // At least three even degrees in H7, and an even three-free
            // degree of Hq outside H7.
            bool threeq=true;
            for(int a=0; a<d; ++a)
                if(seq[a]%7 && seq[a]%p[3]==0 && seq[a]%low(1)==0)
                    threeq=false;
            int need_even=max(0,3-t.seen[2])+int(threeq);
            reserve(f.odd+need_even,min<int64_t>(low(0),42));
            reserve(need_even,42);
            reserve(6-t.seen[2],42);
            for(int i=1; i<4; ++i)
                if(f.triples[i]) reserve(1,low(0)*low(i));
        }
        if (loud11) {
            // At two fours there are seven odd nonunits, one in H5.
            int count=m==2?7:3;
            reserve(lows[0]>=60?3+count:4,300000001);
            reserve(4+max(0,count-1-t.at[0]),low(0));
            if (m==2) reserve(9-t.seen[3]+max(0,3-t.at[0]),42);
            reserve(9-t.seen[4],55);
            reserve(9-t.seen[3],42);
            reserve(10-t.seen[3]-t.seen[4]+t.cross711,42);
        }
        reserve(max(need[0],f.odd),low(0));
        reserve(f.small,4*oddmin);
        reserve(f.small_odd,low(0)*oddmin);
        reserve(f.high,3*low(0));
        for (int a=0;a<np;++a) {
            int i=J[a];
            int b0 = p[i]==5 ? 20 : p[i]==7 ? 21 : 2*p[i];
            if (trio && p[i]==5) b0=10000;
            if (p[i]==7 && j[i]==1 && (both || six711 || (k==4 && (rare ||
                      (m>=3 && p[2]==5 && p[3]==7))))) b0=42;
            if (fresh5 || low57 || joined || bundle6) {
                if (p[i]==7) b0=r==78 && low57 ? 14001:42;
                if (p[i]==11 && j[i]<=2) b0=55;
                if (p[i]==13 && j[i]==1) b0=52;
                if (p[i]==17 && j[i]==1) b0=102;
            }
            if(lowjoint79 && p[i]==5)b0=max(b0,lowbound79+1);
            reserve(req[a],b0);
            if(high_early) reserve(req[a]+1,min(b0,high_early));
            if (j[i]%2 && !t.coom[i]) reserve(1,low(0)*p[i]);
            for (int c=0;c<a;++c) {
                int u=J[c];
                if (t.pt[i][u]) reserve(1,p[i]*p[u]);
            }
        }
        for (int i=0;i<k;++i) {
            if (sparse>>i & 1) reserve(need[i],low(i));
            if (i && need_four && !t.hit[i]) reserve(1,4*low(i));
            if (!i || (sparse>>i & 1) || j[i])
                for (int c=0;c<k;++c)
                    if (c!=i && (missing[i]>>c & 1))
                        reserve(1,low(i)*p[c]);
        }
        if (high3+inactive>h) return;
    }

    // Reservations for the signed degree equations and the residual Gram minor.
    int fixed_need=0, extra_gram=0, moving_need=0;
    int64_t gram_floor=1;
    if (gramplus) {
        assert(pooled);
        int charged=0, xp=0, n=bits(solo);
        int mover=0;
        for(int i=2;i<k;++i) if (j[i]==2 && (p[i]==7 || p[i]==11)) {
            mover=p[i];
            break;
        }
        const bool eight=(k<=5 || splitk6) && !rare;
        const int fcount=eight ? 7:6;
        const int gram=eight ? max(int(n>0),n-2):max(0,n-1);
        gram_floor=int64_t(k==6 ? (splitk6 ? (rare ? 3:5) : 1):(rare ? 4:5))*twopart;
        gram_floor=max<int64_t>(gram_floor,triple_min);
        moving_need=mover ? 2:0;
        for (int i=off; i<d; ++i) {
            int a=seq[i],mask=maskof(a);
            if (bits(mask)==1 && (mask&solo)) continue;
            bool moving=false, fixed=true;
            for (int u=2; u<k; ++u) if (j[u]==2 && (p[u]==7 || p[u]==11) && a%p[u]==0) {
                int c=a/p[u]%p[u];
                if (c==1 || c==p[u]-1) {
                    fixed=false;
                    if (p[u]==mover) moving=true;
                }
            }
            if (moving) --moving_need;
            bool hit=false;
            if (fixed && a%4==0 && a>=gram_floor && (!eight || a%twopart==0)) {
                if(k==6 && !splitk6) hit=true;
                for (int j=1; j<k; ++j)
                    hit|=!(t.large>>j & 1) && a%t.mx[j]==0;
            }
            if (hit) ++xp;
            if (hit || (mask&solo) || moving) ++charged;
        }
        moving_need=max(moving_need,0);
        fixed_need=max(0,fcount-xp);
        extra_gram=fcount+gram+int(mover!=0)*2-charged;
    }

    // At both single primes in 235713, five neutral hits
    // and two positions with high dyadic valuation, all outside
    // the six-companions and the charges for high 3-activity.
    int fixed713=0, high713=0, residual713=0;
    int pairpart=twopart, pairlevel=level;
    if ((r==76 || wide4) && k==6 && m==4 && p[1]==3 && p[2]==5 && p[3]==7 &&
        p[4]==11 && p[5]==13 && j[2]==1 && j[3]==2 && sparse==48 &&
        nq==1 && edges[0]==3 && lows[0]>=120) {
        assert(pooled && stronger && K<=300000000);
        fixed713=5; high713=1;
        pairpart=600000002; pairlevel=300000001;
    }

    if (r<=78 && k==5 && m==4 && digit[3]==1 && p[1]==3 && p[2]==5 && p[3]==7 &&
        p[4]==13 && j[2]==1 && sparse==24 && twopart>=256 &&
        nq==1 && edges[0]==3) {
        assert(pooled && stronger && level>=32 && twopart>=256);
        int h=lows[0];
        int step=2, residue=0;
        if (t.pstart[3]) {
            int g=0;
            for (int d=t.pstart[3]; d>1; d/=7) ++g;
            step=12; residue=(26-2*g)%12;
        }
        while(h<29 && ((1<<h)<twopart || h%step!=residue)) ++h;
        pairpart=max(twopart,1<<min(29,h));
        pairlevel=max(level,1<<min(29,h/2+1));
        residual713=6;
        fixed713=5;
        high713=2;
        for (int i=off; i<d; ++i) {
            int a=seq[i];
            bool large=a%4==0 && 2*a>=pairpart;
            if (fixed713 && large) --fixed713;
            if (high713 && a%pairlevel==0 && !(maskof(a)&~3)) --high713;
            if (a!=t.pstart[3] && a!=t.pstart[4] && (large || a%5==0 || a%7==0 || a%13==0))
                --residual713;
        }
    }

    bool gram4=false;
    if (short4 && pooled && lone23 && twopart>=64) {
        bool a = lows[0]>=120 || lows[1]>=120;
        gram4 = k==5 && p[2]==5 && p[3]==7 && p[4]==11 && sparse==4 && j[3]==1 && j[4]==1;
        if(narrow5) gram4=true;
        if(k==5 && p[2]==5 && j[2]==1) {
            if(p[3]==7 && p[4]==11 && j[3]==1 && sparse==16 &&
               (lows[0]>=83 || lows[1]>=104)) gram4=true;
            if(p[3]==7 && p[4]==13 && j[4]==1 && sparse==8 &&
               (lows[0]>=96 || lows[1]>=120)) gram4=true;
            if(p[3]==7 && p[4]==13 && j[3]==1 && sparse==16 && a) gram4=true;
            if(p[3]==7 && p[4]==17 && j[4]==1 && sparse==8 && (lows[0]>=30 || lows[1]>=120)) gram4=true;
            if(p[3]==11 && p[4]==17 && j[3]==1 && sparse==16 && a) gram4=true;
        }
        if(k==6 && p[2]==5 && p[3]==7 && j[2]==1 && a) {
            if(p[4]==11 && p[5]==13 && j[4]==1 && j[5]==1 && sparse==8) gram4=true;
            if(p[4]==11 && p[5]==13 && j[3] && sparse==48 && nq==1) gram4=true;
            if(p[4]==11 && p[5]==17 && j[3]==1 && j[4]==1 && sparse==32) gram4=true;
            if(p[4]==11 && p[5]==17 && j[3]==2 && j[5]==1 && sparse==16) gram4=true;
        }
        if(gram4) {
            assert(stronger && bits(solo)>=3);
            pairpart=max(twopart,1<<min(29,lows[0]));
            pairlevel=max(level,1<<min(29,lows[0]/2+1));
            if(lows[0]>=31) pairpart=600000002;
            if(lows[0]>=59) pairlevel=300000001;
            fixed713=5;high713=stage4[0]%2==0 && rem4[0]%2==0 ? 2:1;
            residual713=3+bits(solo);
            for(int i=off;i<d;++i) {
                int x=seq[i],mask=maskof(x);
                bool large=x%4==0 && x>=pairpart/2;
                if(fixed713 && large)--fixed713;
                if(high713 && x%pairlevel==0 && !(mask&~3))--high713;
                if(large || (bits(mask)>1 && (mask&solo)))--residual713;
            }
        }
    }
    // At two sparse primes 5,13 the raised companion child
    // covers all odd-triple alternatives.
    if(short4 && pooled && lone23 && r==78 && k==5 &&
       p[2]==5 && p[3]==7 && p[4]==13 && sparse==20 && j[3]==2 &&
       nq==1 && edges[0]==3 && !exjob && lows[0]>=60 && lows[1]>=38 &&
       lows[2]==3 && lows[4]==3 && (lows[0]>=120 || lows[1]>=120)) {
        assert(stronger && !gram4 && K<=300000000);
        pairpart=600000002;
        pairlevel=300000001;
        fixed713=6;
        high713=1;
    }
    bool deep5=narrow5 && twopart>=64;
    int hits5=0, extra5=0, power5=0;
    if(deep5) {
        int minex=lows[0];
        while(minex<30 && (1<<minex)<twopart)++minex;
        if(minex%2)++minex;
        int top=1<<min(minex,30);
        pairpart=max(twopart,top);
        pairlevel=max(level,1<<min(29,minex/2+1));
        hits5=5;extra5=6;power5=2;
        for(int i=off;i<d;++i) {
            int x=seq[i];
            bool large=x%4==0 && x>=pairpart/2;
            if(large && hits5)--hits5;
            if((large || x%5==0 || x%7==0 || x%13==0) && maskof(x)!=4 && extra5)--extra5;
            if(x%pairlevel==0 && !(maskof(x)&~3) && power5)--power5;
        }
    }
    bool paired4=(((r==78 && low57 && m==2) || (m==4 && (((r==76 || wide4) && k>=5) || ((r==77 || r==78) && k==4)))) && pooled && lone23 && t.six>=2 && t.eighteen<3*t.six);
    int residue4=0, rezany=0;
    int64_t rfloors[3]={0,0,0};
    if(paired4) {
        int64_t maximum[N]={}, min1=300000001;
        for(int i=0;i<k;++i) {
            maximum[i]=max(t.mx[i],definite[i]);
            if(t.large>>i&1)maximum[i]=max<int64_t>(maximum[i],K+1);
            int64_t c=maximum[i]*(i==0?3:(i==1?2:6));
            min1=min(min1,c);
        }
        int unm=all;
        residue4=3;
        int unionpaid=0;
        for(int z=off;z<d;++z) {
            int a=seq[z];
            if(a<=6 || a%6) continue;
            bool mixed=(a%9==0 && a%4==2) || a%9!=0;
            int rm=0;
            for(int i=0;i<k;++i) if(!(t.large>>i&1) && a%maximum[i]==0) rm|=1<<i;
            if(rm && (z==off || seq[z-1]!=a)) {
                unm&=~rm;
                --residue4;
                mixed=true;
            }
            if(mixed) ++unionpaid;
        }
        residue4=max(residue4,int(unm!=0));
        rezany=max(0,t.six+2*(t.six%2)+(t.six+1)/2+3-unionpaid);
        rfloors[0]=rfloors[1]=rfloors[2]=min1;
        for(int i=0;i<k;++i)if(unm>>i&1)
            rfloors[0]=max(rfloors[0],maximum[i]*(i==0?3:(i==1?2:6)));
    }
    int ymin = *min_element(t.mx+1, t.mx+k);
    Int odd_limit = L/max(8, t.mx[0]);
    Int small_limit = L/(4*ymin);
    Int small_odd_limit = odd_limit/ymin;
    odd_limit *= odd_limit;
    small_limit *= small_limit;
    small_odd_limit *= small_odd_limit;
    assert(f.odd >= f.small_odd);
    assert(f.small >= f.high);

    // Nonsix labels active at 2 in the 3-blocks of active sixes.
    int helper = 0;
    if ((lone23 || extended) && t.six) {
        int active = (t.six+1)/2;
        int bcases = min(active, t.eighteen/9);
        helper = max(0, (active-bcases+1)/2-t.helpers);
    }
    // Later candidates have no greater weight. A break below uses
    // an upper bound nonincreasing in b, or an obligation that can
    // no longer be met. Candidate-specific failures use continue.
    int highpure4[N]={};
    if(short4 || exact_six) for(int i=2;i<k;++i) if((sparse>>i&1) && sparse_floor4[i]>p[i]*p[i]) {
        int missed=(p[i]-1)*(lead5 && i==2 ? 2:1);
        if(mustsingle>>i & 1)missed=p[i];
        if(i==4 && stripe==4)missed=22;
        if(exact_six && paired511 && i==2)missed=10;
        for(int l=off;l<d;++l)
            if(seq[l]>=sparse_floor4[i] && maskof(seq[l])==(1<<i))--missed;
        highpure4[i]=max(0,missed);
    }
    bool check_charge = stripe==3 && k==5;
    for (int z = start; z <= int(B.size()); ++z) {
        bool last = z == int(B.size());
        int b = last ? K+1 : B[z].b;
        if (smallmix && b>6 && (r==75 ? (t.six<10 || t.six==11 || t.six>(j[2]==1?16:18)) : (t.six<12 || t.six>18 || t.six%2))) break;
        if (mixprime && b>2*mixprime && t.mixtens<2*(mixprime-1)) break;
        if (twentyten && b>10 && t.mixtens<20) break;
        if (mixprime && exjob && b>50 && t.mixmax<50) break;
        if (repeat && b != t.prev) break;
        if (t.freq1 == 1 && t.dup7 != b) break;
        if (t.sign11==1 && t.paired11!=b) break;
        if (t.prev && t.prev != b) {
            if (check_charge) {
                // Six signed hits, the moving pair, and a residual column.
                int pure=0, paid=0;
                for (int i=off;i<d;++i) {
                    int x=seq[i];
                    if (x%7==0 && maskof(x)==8) ++pure;
                    else if (x%5==0 || x%7==0 || x%11==0 ||
                            (!(t.large&2) && x%4==0 && x%max(1,t.mx[1])==0))
                        ++paid;
                }
                if (h<max(0,13-pure)+max(0,9-paid-max(0,pure-13))) return;
                if (h<(t.pbest[3]?0:6)+max(0,8-paid)) return;
                check_charge=false;
            }
            if (single711 && t.pstart[3]==t.prev && t.run!=21) return;
            if (paired511 && ((t.pstart[2]==t.prev && t.run!=10) ||
                              (t.pstart[4]==t.prev && t.run!=11))) return;
            if (low57 && t.pstart[2]==t.prev && t.run%5) return;
            if (stripe>=0 && t.pstart[stripe]==t.prev) {
                if (t.run%p[stripe]) return;
                if (stripe==4 && t.run!=22) return;
            }
            if (k==5 && m==6 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==13 &&
                (sparse&4) && j[3]==1 && j[4]==1 && r<=74 &&
                t.pstart[2]==t.prev && t.run!=5 && t.run!=10 && t.run!=15) return;
            for (int i = 1; i < k; ++i)
                if ((sparse>>i & 1) && t.pstart[i] == t.prev && t.run < p[i])
                    return;
        }
        if (!last && exact && exact % b != 0) continue;
        Int w = last ? tail : B[z].wt;
        Int u = least(vac, (w+35)/36); // the vacuum, since M >= 6b
        if (t.left > h*w+u) break;
        if (!last && w >= t.left) continue;

        // Q records disjoint active requirements. Other counts a
        // subset disjoint from the dyadic blocks of all sixes.
        // Simple counts isolated sparse pure powers, which cannot
        // represent full prime powers of M.
        int quota = 0, other = 0, simple = 0;
        int pooled_count=0, pure_even=0, excess713=0;
        Int pooled_weight=0;
        Int allowed = 0, oa = 0, ia = 0;
        for (int g = 0; g < int(Q.size())-np; ++g) {
            Int before=allowed;
            Request a = Q[g];
            int n = max(0, a.quota-t.used[g]);
            if (twentyten && a.mask==5) n=max(n,20-t.mixtens);
            if ((fresh5 || low57 || short4 || exact_six) && bits(a.mask)==1) {
                int i=__builtin_ctz(a.mask);
                n=max(n,t.lead_required[i]-t.used[g]);
            }
            bool single = bits(a.mask) == 1;
            if (!single && (a.mask & 1) && a.quota >= 16) {
                int i = __builtin_ctz(a.mask ^ 1);
                if (t.mx[i] > p[i]) {
                    int paid = 0;
                    for (int pos = 0; pos < d; ++pos) {
                        int x = seq[pos];
                        if (x % (2*p[i]) == 0 && x > 2*p[i] && maskof(x) == a.mask)
                            ++paid;
                    }
                    if (mixprime==p[i]) {
                        int64_t minq=max(t.mx[i],definite[i]);
                        paid=(int64_t(t.mixmax)*t.mixmax>=4*mixprime*minq) ? t.mixready : 0;
                        if (b==t.prev && b>2*mixprime && b%4==2 && b%mixprime==0 && maskof(b)==a.mask &&
                                int64_t(b)*b>=4*mixprime*minq)
                            paid+=t.run%(2*(mixprime-1));
                    }
                    int v = max(0, a.quota/2-paid);
                    n = max(n, v);
                    Int limit = L/(p[i]==mixprime ? 2*p[i]*p[i] : 4*p[i]);
                    if (p[i]==mixprime) {
                        int64_t minq=max(t.mx[i],definite[i]), B=2*mixprime*mixprime;
                        while (B*B<4*mixprime*minq || B<b) B*=mixprime;
                        limit=L/B+1;
                    }
                    allowed -= v*most(Int(0), floors[z][g]-limit*limit);
                }
            }
            if (p[1] == 3 && a.mask == 3 && a.quota == 8 && a.allowed == 3) {
                int paid = 2*t.cpairs;
                if (b == t.prev && b >= 18 && b % 12 == 6 && maskof(b) == 3 && t.run % 2)
                    ++paid;
                n = max(n, (8-(t.used[g]-t.six)-paid+1)/2);
            }
            if (single) {
                int i = __builtin_ctz(a.mask);
                int low = (t.large>>i & 1) ? K+1 : t.mx[i];
                if ((sparse>>i & 1) && Int(t.pbest[i])*t.pbest[i] < Int(low)*p[i]) {
                    int partial = t.prev == b && maskof(b) == a.mask ? t.run : 0;
                    n = max(n, (p[i]-1)*(lead5 && i==2 ? 2:1)-partial);
                }
                if ((sparse>>i & 1) && !dense) {
                    if(highpure4[i]>0) {
                        n=max(n,highpure4[i]);
                        Int u4=L/sparse_floor4[i]+1;
                        Int reduced=highpure4[i]*most(Int(0),floors[z][g]-u4*u4);
                        allowed-=reduced;ia-=reduced;oa-=reduced;
                    }
                    if(gram4) excess713+=((t.used[g]+n)%2==0);
                    else if (residual713>0 && i>=3) excess713+=max(0,n-max(0,p[i]-t.used[g]));
                    if (gramplus && (solo & a.mask)) pure_even += ((t.used[g]+n)%2==0);
                    simple += n;
                    ia += n*floors[z][g];
                }
            }
            if (single ||
                (!(a.mask & 1) && (a.quota >= 12)) ||
                ((a.mask & 1) && !(a.mask & 2))) {
                other += n;
                oa += n*floors[z][g];
            }
            allowed += n*floors[z][g];
            quota += n;
            if (pooled && !(a.mask&2)) {
                pooled_count+=n;
                pooled_weight+=allowed-before;
            }
        }

        if (pooled) {
            int addhelp = extended && (top3>9 || b>18) ? helper : 0;
            if (pooled_count+high3+inactive+addhelp>h) break;
            Int loss=0;
            if (high3) {
                Int bound=L/top3+1;
                loss=high3*most(Int(0),w-bound*bound);
            }
            if (addhelp) loss+=addhelp*most(Int(0),w-scale/144);
            for (int q=0;q<12 && lowb[q]>b;++q) {
                Int bound=L/lowb[q]+1;
                loss+=most(Int(0),w-bound*bound);
            }
            if ((h-pooled_count)*w+pooled_weight+u-loss<t.left) break;
        }

        // Charge only equal pairs (6u,6u), u odd >=3. An odd
        // number of sixes additionally requires three eighteens.
        int due = t.six;
        if (b > 6) {
            int triple = 3*(t.six % 2);
            if (b > 18 && t.eighteen < triple) break;
            int extras = max(0, t.eighteen-triple);
            int pairs = t.pairs - t.eighteen/2 + extras/2;
            int partial = (t.prev == b && b >= 18 && b % 12 == 6
                           && (p[1]!=3 || star[1]>3 || b%18==0)
                           && (b == 18 ? extras : t.run) % 2);
            due = max(0, triple-t.eighteen) + max(0,2*(t.six/2-pairs)-partial);
        }
        if ((stronger || fresh5 || gramplus || early) && pooled) {
            // P2 hits, pure/active groups, six-companions and high activity.
            int height=max({f.extra,seven_extra,half4});
            int cold=0;
            for (int i=0;i<np;++i) {
                int a=J[i];
                if (p[a]==5) cold=max(cold,2-t.seen[a]);
                if (p[a]==11) cold=max(cold,1-t.seen[a]);
            }
            height=max(height,cold);
            bool h7 = (newfour || low57) && p[2]==5 && p[3]==7 && j[3]==1;
            int proper7 = h7 ? max(0,4-t.seen[3]):0;
            int separate = h7 && m>=2 ? int(!t.hit[1])+int(!t.hit[2]):0;
            height=max(height,proper7+separate);
            if (gramplus) {
                height=max(height,fixed_need+moving_need);
                height=max(height,extra_gram-pure_even);
            }
            int overlap=max(due,high3);
            if(short4 && j5==1 && j7==2 && lone23)
                if(pooled_count+overlap+5-t.un57>h) break;

            if (pooled_count+overlap+height+high_dyadic>h) break;
            auto damage = [&](int64_t cutoff) -> Int {
                Int a=L/cutoff+1;
                return most(Int(0),w-a*a);
            };
            Int l18=damage(18), l3=damage(top3);
            if (((r==78 && low57 && m==2) || (m==4 && (((r==76 || wide4) && k>=5) || ((r==77 || r==78) && k==4)))) && lone23 && t.six && (top3>9 || b>18)) {
                int left=max(0,t.six-t.eighteen/9);
                l18=damage(floors4[z][0]);
                Int lhelp=damage(b>18 ? floors4[z][1]:12);
                Int lhelp2=damage(b>18 ? floors4[z][2]:12);
                int hh=max(0,(left+1)/2-t.allhelpers);
                auto improve=[&](int left,int paid,int triples,int base,bool active,int &block) {
                    block=0;
                    if(b<=18)return base;
                    int uncovered=max(0,left-paid-t.twelve);
                    int rem=t.prev==b && b%6==0 && b%9 && (!active || maskof(b)==3) ? t.run%3:0;
                    int n=max(base,(uncovered-3*triples-rem+1)/2);
                    while(n+3*triples+3*((n+rem)/3)<uncovered) ++n;
                    block=uncovered;
                    return n;
                };
                int block=0;
                hh=improve(left,t.allhelpers,t.special4,hh,false,block);
                int miss3=!t.hit[1];
                if (pooled_count+overlap+hh+miss3>h) break;
                Int more=most(l18,l3)*min(due,high3)+l18*max(0,due-high3)
                         +l3*max(0,high3-due)+hh*lhelp+miss3*damage(floors4[z][4]);
                if ((h-pooled_count)*w+pooled_weight+u-more<t.left) break;
                if (paired4 && b>18) {
                    int actual=due+hh;
                    if(block>hh && t.eighteen<18) {
                        int qpaid=4*t.foursix4+(t.prev==b && b%36==18 ? t.run%4:0);
                        actual=min(due+block,hh+max(due,12-qpaid));
                    }
                    int req=max(rezany,actual+residue4);
                    if(pooled_count+req>h) break;
                    Int charge=due*l18+hh*lhelp+(req-due-hh-residue4)*damage(12);
                    for(int i=0;i<residue4;++i) charge+=damage(max<int64_t>(rfloors[i],floors4[z][3]));
                    if ((h-pooled_count)*w+pooled_weight+u-charge<t.left) break;
                }
                int ac=max(0,(t.six+1)/2-t.eighteen/9);
                hh=max(0,(ac+1)/2-t.halfhelpers);
                hh=improve(ac,t.halfhelpers,t.specials4,hh,true,block);
                if(deep5) {
                    int extra=max(hits5,extra5-((t.used[1]+pooled_count)%2==0));
                    int live=max(power5,hh);
                    if(pooled_count+overlap+extra+live>h) break;
                    Int charge=most(l18,l3)*min(due,high3)+l18*max(0,due-high3)
                         +l3*max(0,high3-due)+hits5*damage(pairpart/2)+(extra-hits5)*damage(20);
                    Int high=damage(pairlevel);
                    charge+=most(high,lhelp2)*min(hh,power5)+lhelp2*max(0,hh-power5)+high*max(0,power5-hh);
                    if((h-pooled_count)*w+pooled_weight+u-charge<t.left) break;
                }
                int cold4=max(f.small,seven_extra);
                for(int a=0;a<np;++a) {
                    int i=J[a];
                    int n=p[i]==5?2:(p[i]==7?(j[i]==2 ? 4:(six711?2:1)):1);
                    cold4=max(cold4,n-t.seen[i]);
                }
                if (pooled_count+overlap+hh+cold4>h) break;
                more=most(l18,l3)*min(due,high3)+l18*max(0,due-high3)
                         +l3*max(0,high3-due)+hh*lhelp2+cold4*damage(20);
                if ((h-pooled_count)*w+pooled_weight+u-more<t.left) break;
            }
            if ((r==76 || r==77 || r==78) && m==2 && k==5 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==13 &&
                 j[2]==1 && j[4]==1 && sparse==8 && lone23 && t.six && b>18) {
                int left=max(0,t.six-t.eighteen/9);
                int hh=max(0,(left+1)/2-t.allhb);
                int rem=t.prev==b && b%6==0 && b%9!=0 ? t.run%3 : 0;
                int need=left-t.allhb-t.twelve-3*t.triphb;
                while (hh+3*((hh+rem)/3)<need) ++hh;
                int miss3=!t.hit[1];
                if (pooled_count+overlap+hh+miss3>h) break;
                Int more=most(l18,l3)*min(due,high3)+l18*max(0,due-high3)
                         +l3*max(0,high3-due)+hh*damage(12)+miss3*damage(36);
                if ((h-pooled_count)*w+pooled_weight+u-more<t.left) break;
                if(t.eighteen<3*t.six) {
                    int extra=max(0,t.six+2*(t.six%2)+(t.six+1)/2+3-t.sixhb-due-hh);
                    if(pooled_count+due+hh+extra>h)break;
                    if((h-pooled_count)*w+pooled_weight+u-due*l18-(hh+extra)*damage(12)<t.left)break;
                }
            }
            if (mixprime || twentyten) {
                // Five-active or seven-active quota, sixes, proper positions,
                // helpers, and maximum three-active denominators.
                int a=k==4 && mixprime==7 ? 2:3;
                int proper=max(0,(p[a]-1)-t.seen[a]);
                int extras=twentyten ? max(0,3-t.aux5) : 0;
                int odd11=(k==5 && !t.seen[4]);
                int hit3=(k==4 && !t.hit[1]);
                int hitq=(k==4 && !t.hit[5-a]);
                int a6=(t.six+1)/2;
                int helpers=max(0,(a6-min(a6,t.eighteen/9)+1)/2-t.helperM);
                int otherdue=max(0,due-(k==4 ? (a==2?0:2) : twentyten?2:4));
                int h3=(top3>9 || b>18) ? high3 : 0;
                int cnt=proper+extras+odd11+hit3+hitq+helpers+max(h3,otherdue);
                if (pooled_count+cnt>h) break;
                Int loss=most(l18,l3)*min(otherdue,h3)+l18*max(0,otherdue-h3)
                         +l3*max(0,h3-otherdue)+helpers*damage(12)
                         +proper*damage(p[a]==5?20:42)+extras*damage(40)+odd11*damage(55);
                if (k==4) {
                    int iq=5-a;
                    int64_t H3=max(t.mx[1],definite[1]), Hq=max(t.mx[iq],definite[iq]);
                    loss+=hit3*damage(4*H3)+hitq*damage(4*Hq);
                    int missing3=1,missingq=1;
                    for (int i=off;i<d;++i) if (seq[i]%p[a]==0) {
                        if (seq[i]%H3==0) missing3=0;
                        if (seq[i]%Hq==0) missingq=0;
                    }
                    if (proper<missing3+missingq) break;
                    Int base=damage(p[a]==5 ? 20:42);
                    if (missing3) loss+=damage(p[a]*H3)-base;
                    if (missingq) loss+=damage(p[a]*Hq)-base;
                }
                if ((h-pooled_count)*w+pooled_weight+u-loss<t.left) break;
            }
            Int cost=most(l18,l3)*min(due,high3)+
                     l18*max(0,due-high3)+l3*max(0,high3-due);
            if (inactive11) {
                if (inactive11+max(high3,due+high11)>h) break;
                Int extra=most(cost,due*l18+high11*damage(power11));
                extra+=4*damage(300000001)+(odd11-4)*damage(lows[0]>=60?300000001:1024)
                         +(inactive11-odd11)*damage(42);
                if (h*w+u-extra<t.left) break;
            }
            if (fixed713 || high713 || residual713>0) {
                const int plus=max(0,residual713-fixed713-excess713);
                if (pooled_count+overlap+fixed713+high713+plus>h) break;
                Int more=cost+fixed713*damage(pairpart/2)+high713*damage(pairlevel)+plus*damage(20);
                if ((h-pooled_count)*w+pooled_weight+u-more<t.left) break;
            }
            if (high_dyadic) cost+=high_dyadic*damage(level);
            for (int i=0;i<height;++i) {
                int64_t lim=1;
                if (i<large_hits || i<f.odd) lim=max<int64_t>(lim,twopart);
                if (i<half4) lim=max<int64_t>(lim,halfbound);
                if (i<f.small) lim=max<int64_t>(lim,20);
                if (i<f.small_odd) lim=max<int64_t>(lim,int64_t(5)*twopart);
                if (i<seven_extra) lim=max<int64_t>(lim,21);
                if (i<proper7) lim=max<int64_t>(lim,r==78 && low57 ? 14001:42);
                if (i<proper7+separate) lim=max<int64_t>(lim,20);
                if (lim<=b) break;
                cost+=damage(lim);
            }
            if ((h-pooled_count)*w+pooled_weight+u-cost<t.left) break;
            if (gramplus) {
                int count=max(fixed_need+moving_need,extra_gram-pure_even);
                int64_t fixed_floor=gram_floor;
                if((r==77 || (r==78 && m==6)) && lone23) l18=damage(floors4[z][0]);
                Int more=most(l18,l3)*min(due,high3)+
                        l18*max(0,due-high3)+l3*max(0,high3-due);
                if (high_dyadic) more+=high_dyadic*damage(level);
                if ((r==77 || (r==78 && m==6)) && lone23 && b>18 && t.six) {
                    int active=max(0,(t.six+1)/2-t.eighteen/9);
                    int need=max(0,(active+1)/2-t.halfhelpers);
                    int rem=t.prev==b && b%6==0 && b%9!=0 && maskof(b)==3 ? t.run%3:0;
                    int left=active-t.halfhelpers-t.twelve-3*t.specials4;
                    while(need+3*((need+rem)/3)<left) ++need;
                    if (pooled_count+overlap+count+need>h) break;
                    more+=max(0,need-high_dyadic)*damage(floors4[z][2]);
                } else if (lone23 && (top3>9 || b>18) && helper>high_dyadic) {
                    if (pooled_count+overlap+count+helper>h) break;
                    more+=(helper-high_dyadic)*damage(12);
                }
                for (int i=0; i<count; ++i) {
                    int64_t move=42, residual=20;
                    if((r==77 || (r==78 && m==6)) && lone23) {
                        if(k>=4 && p[2]==5 && p[3]==7 && j[3]==2)move=max(42,triple_min);
                        else if(k>=5 && p[4]==11 && j[4]==2)move=110;
                    }
                    int64_t c=i<fixed_need ? fixed_floor:i<fixed_need+moving_need ? move:residual;
                    if (c>b) more+=damage(c);
                }
                if ((h-pooled_count)*w+pooled_weight+u-more<t.left) break;
            }
            if ((newfour || early || (fresh5 && lone23)) && helper && (top3>9 || b>18)) {
                // Omit the odd count when it could overlap the extra
                // positions required by the sixes.
                int group=max({f.small,cold,seven_extra,proper7+separate});
                if(pooled_count+overlap+helper+group>h) break;
                Int more=most(l18,l3)*min(due,high3)+l18*max(0,due-high3)
                       +l3*max(0,high3-due)+helper*damage(12);
                for(int i=0;i<group;++i) {
                    int64_t limit=1;
                    if(i<f.small)limit=20;
                    if(i<f.small_odd)limit=max(limit,int64_t(5)*twopart);
                    if(i<seven_extra)limit=max<int64_t>(limit,21);
                    if(i<proper7)limit=max<int64_t>(limit,r==78 && low57 ? 14001:42);
                    if(i<proper7+separate)limit=max<int64_t>(limit,20);
                    if(limit<=b)break;
                    more+=damage(limit);
                }
                if ((h-pooled_count)*w+pooled_weight+u-more<t.left) break;
            }
        }
        if (due+f.extra+other+extra_proper > h || due+f.odd+other+further > h)
            break;
        Int pay = least(w, scale/324);
        if (seven_extra) {
            int free_slots=h-other-helper-due-seven_extra;
            if (free_slots<0) break;
            if (free_slots*w+oa+u+helper*least(w,scale/144)+due*pay+
                    seven_extra*least(w,(scale+440)/441)<t.left) break;
        }
        if (helper) {
            int disjoint = max(f.small, even_proper+f.small_odd);
            if (k <= 5 && m == 6 && !rare) disjoint = max(disjoint, f.odd+further);
            if (h < other+helper+due+disjoint) break;
            Int help_cost = least(w, scale/144);
            if ((h-other-helper-due-f.small)*w + oa+u+helper*help_cost+
                due*pay+f.small*least(w, small_limit) < t.left) break;
        }

        // Several upper bounds on the total mass of the same suffix.
        // Never add savings whose assigned positions might overlap.
        Int plain = least(w, k >= 6 ? scale/64 : odd_limit);
        Int small = least(w, small_limit);
        Int hits = (f.extra-f.small)*plain + f.small*small;
        Int rest = (h-other-due-f.extra)*w + oa + u + due*pay;
        if (rest+hits < t.left) break;
        if (k == 4 && m >= 4 && !rare) {
            Int height = t.large & 1 ? K+1 : t.mx[0];
            Int saved = 0;
            for (int i = 1; i < 4; ++i) if (f.triples[i]) {
                Int part = (t.large>>i & 1) ? K+1 : t.mx[i];
                Int limit = L/(height*part)+1;
                saved += f.triples[i]*most(Int(0), small-limit*limit);
            }
            if (rest+hits-saved < t.left) break;
        }
        if (f.high) {
            Int height = t.large & 1 ? K+1 : t.mx[0];
            Int limit = L/(3*height)+1;
            if (rest+hits-f.high*most(Int(0),small-limit*limit) < t.left) break;
        }
        Int owed_odd = (f.odd-f.small_odd)*least(w,odd_limit)
                       + f.small_odd*least(w,small_odd_limit);
        if ((h-other-due-f.odd-even_proper)*w+oa+u+due*pay+owed_odd+
            even_proper*least(w,scale/196) < t.left) break;
        if (simple+f.even > h ||
            (h-simple-f.even)*w+ia+u+f.even*least(w,scale/64) < t.left) break;
        if (quota+inactive > h) break;
        Int cut = 0, best57 = 0;
        for (int a = 0; a < np; ++a) {
            Int best = floors[z][Q.size()-np+a];
            cut = most(cut, (w-best)*req[a]);
            if (p[J[a]] == 5 || p[J[a]] == 7) best57 = max(best57, best);
        }
        cut = most(cut, need57*(w-best57));
        if (allowed+(h-quota)*w+u-cut < t.left) break;
        if (allowed+(h-quota-f.extra)*w+u+hits < t.left) break;
        if (simple+(msum+k-3)/(k-2) > h) break;

        // At a required full p-part, a missing prime t in the
        // support mask requires at least one denominator >= M_p*t.
        bool fail = false;
        for (int i = 0; i < k; ++i) if (need[i]) {
            int a = t.mx[i];
            if ((sparse>>i & 1) && !t.pstart[i]) {
                int first = p[i];
                while (first < b) first = first > K/p[i] ? K+1 : first*p[i];
                a = max(a, first > K/(first/p[i]) ? K+1 : first*(first/p[i]));
            }
            if (t.large>>i & 1) a = K+1;
            int multiplier = 1;
            for (int c = 0; c < k; ++c)
                if ((missing[i]>>c & 1) && c != i)
                    multiplier = max(multiplier, p[c]);
            if (need_four && i && !t.hit[i]) multiplier = max(multiplier,4);
            Int single = L/(Int(a)*multiplier)+1;
            Int usual = L/a+1;
            Int needed = least(w,single*single)+(need[i]-1)*least(w,usual*usual);
            if ((h-simple-need[i])*w+ia+u+needed < t.left) {
                fail = true;
                break;
            }
        }
        if (fail) break;
        if (last) {
            for (int a = 0; a < np; ++a) {
                int i = J[a];
                if (t.rem[i] && absz(t.s[i]) >
                    packet_l1(t,i)*(L/(K+1)+1)+j[i]*least(q,L/(6*(K+1))+1)) fail = true;
            }
            if (!fail) {
                ++unresolved;
                if (emit_prefixes) {
                    cout << "P " << id << ' ' << rare << ' ' << d-off;
                    for (int i = off; i < d; ++i) cout << ' ' << seq[i];
                    cout << '\n';
                }
            }
            break;
        }
        if (exact && exact < 6*b) break;
        State next = t;
        if (!add(next, B[z])) continue;
        seq[d] = b;
        search(next, d+1, z);
    }
}

bool rare_allowed() {
    if(splitk6) return true;
    if (m != 6 || (k != 4 && k != 5)) return false;
    if (r<=74 && k==5 && p[1]==3 && p[2]==5 && p[3]==7 && p[4]==13 &&
        j[3]==1 && j[4]==1 && sparse==4 && (lows[0]>=80 || lows[1]>=80)) return false;
    if (k == 5)
        return !(p[1] == 3 && p[2] == 5 && p[3] == 7 && p[4] == 13 &&
                 j[2] == 1 && j[3] && j[4] == 1);
    for (int i = 1; i < k; ++i)
        if (p[i] == 7 && j[i] == 2) return false;
    return !(p[1] == 3 && p[2] == 5 && p[3] == 7 && (j[2] || j[3] == 1));
}

int main(int argc, char** argv) {
    assert(argc >= 2 && argc <= 4);
    K = atoi(argv[1]);
    int old = argc >= 3 ? atoi(argv[2]) : 0;
    emit_prefixes = argc == 4;
    assert(K >= 300 && K <= 300000000 && old < K);
    for (int v = 1; v <= MaxR; ++v) {
        SQR[v] = v;
        for (int t = 1; t*t <= v; ++t) SQR[v] = min(SQR[v], 1+SQR[v-t*t]);
    }
    while (readjob()) {
        State initial;
        visits = complete = unresolved = 0;
        bool ready = prepare(initial);
        if (old) {
            // Reconstruct each unclosed prefix. All later nonunit
            // denominators in this branch are strictly greater than old.
            int n;
            cin >> n;
            assert(n >= 0);
            int start = 0;
            while (start < int(B.size()) && B[start].b <= old) ++start;
            for (int i = 0; i < n; ++i) {
                int length;
                cin >> rare >> length;
                assert(length >= 0 && off+length < r && (!rare || rare_allowed()));
                State t = initial;
                int z = 0;
                bool valid = ready;
                for (int h = 0; h < length; ++h) {
                    int b;
                    cin >> b;
                    assert(cin && b <= old && b >= 6);
                    seq[off+h] = b;
                    if (!valid) continue;
                    while (z < start && B[z].b < b) ++z;
                    assert(z < start && B[z].b == b);
                    valid = add(t, B[z]);
                }
                if (valid) search(t,off+length,start);
            }
        } else if (ready) {
            rare = false;
            search(initial, off, 0);
            if (rare_allowed()) {
                rare = true;
                search(initial, off, 0);
            }
        }
        cout << id << ' ' << visits << ' ' << complete << ' ' << unresolved << '\n';
    }
}
