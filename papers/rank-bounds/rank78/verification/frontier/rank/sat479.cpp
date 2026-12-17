// Six fours on four primes. The q-part of each odd degree divisible
// by q is exactly M_q. Test the three simultaneous signed shifts.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_set>
#include <vector>

using I=std::int64_t;
constexpr I L=6814407600LL;
constexpr int n=60;
struct Term {I residue;int sign,a,b;};

I power(int r,int e) {
    I t=1;
    while(e--) t=t*r%L;
    return t;
}

void check(int p,int q) {
    std::array<int,3> P={3,p,q};
    std::vector<Term> odd[3];
    std::unordered_set<I> even[3];
    auto threshold=[](int r) {return r==2?4:(r==3||r==5?2:1);};
    for(int r:{2,3,p,q}) {
        int h=threshold(r);
        assert(power(r,h+n)==power(r,h) && L%r==0);
    }
    for(int i=0;i<3;i++) {
        const int r=i?3:p, s=i==2?p:q;
        for(int a=1;a<n+threshold(r);a++)
        for(int b=1;b<n+threshold(s);b++)
        for(int e=0;e<n+threshold(2);e++)
        for(int sign:{1,-1}) {
            I z=I(__int128(power(r,a))*power(s,b)%L);
            z=I(__int128(z)*power(2,e)%L);
            if(sign<0)z=(L-z)%L;
            if((1+z)%P[i]) continue;
            if(e) {
                even[i].insert(z);
                continue;
            }
            if(i!=2 && b%2==0)continue;
            // An exponent below its threshold is exact.
            if(i==2 && (a<threshold(r) || (b<threshold(s) && 2*s<q*q)))continue;
            odd[i].push_back({z,sign,a,b});
        }
    }
    I visited=0, matches=0;
    for(auto x:odd[0])for(auto y:odd[1]) {
        if(x.b!=y.b) continue;
        for(auto z:odd[2]) {
            if(x.sign*y.sign*z.sign!=1)continue;
            ++visited;
            const I t=(1+x.residue+y.residue+z.residue)/2;
            for(I u:{t,t+L/2})
                if(even[0].count((x.residue+3*L-u)%L)
                && even[1].count((y.residue+3*L-u)%L)
                && even[2].count((z.residue+3*L-u)%L))
                    ++matches;
        }
    }
    std::cout<<p<<' '<<q<<' '<<visited<<' '<<matches<<'\n';
    assert(visited>0 && !matches);
}

int main() {
    for(int q:{11,13}) check(5,q);
}
