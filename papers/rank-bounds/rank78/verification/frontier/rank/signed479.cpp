#include <array>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <algorithm>
using namespace std;
using ll=long long;
ll L=16LL*9*25*7*11*13*31*61;
int p[5]={2,3,5,7,11},H[3]={4,2,2},qj=1,Q=11;
constexpr int T=(1<<21)-1;
uint32_t quick[T+1]={};
unsigned char oq[T+1]={};
struct Z{array<int,5> e;int s,mask,k,l;ll v;};
vector<Z> even[32],odd[32],odds;
unordered_multimap<ll,Z> all[32],od;
int ctr(ll x,int p) {return int((x+p/2)%p)-p/2;}
int wt(int x){return __builtin_popcount(x);}
void build(){
    for(int a=0;a<64;a++)for(int b=0;b<62;b++)for(int c=0;c<60+H[2];c++)for(int d=0;d<2;d++)for(int f=0;f<2;f++){
        Z z;z.e={a,b,c,d,f};ll base=1;z.mask=0;
        for(int i=0;i<5;i++){
            for(int u=0;u<z.e[i];u++)base=base*p[i]%L;
            if(z.e[i])z.mask|=1<<i;
        }
        if(wt(z.mask>>1)<2)continue;
        for(int s:{-1,1}){
            z.s=s;z.v=(L-s*base)%L;
            z.k=ctr(z.v,7);z.l=ctr(qj*z.v,Q);
            if(abs(z.k)>(Q==5 ? 2:1) || abs(z.l)>(Q==11 ? 2:Q==5 ? 1:3) || (qj==2&&a&&abs(z.l)==1))continue;
            if(a)even[z.mask].push_back(z);
            else{odd[z.mask].push_back(z);odds.push_back(z);od.emplace(z.v,z);oq[z.v&T]=1;}
            all[z.mask].emplace(z.v,z);quick[z.v&T]|=uint32_t(1)<<z.mask;
        }
    }
}
bool pair_ok(const Z& a,const Z& b){
    int U=a.mask&b.mask;
    if(!U)return false;
    int g=1;
    for(int i=0;i<5;i++){
        int x=min(a.e[i],b.e[i]);
        if(i<3&&x>=H[i])return true;
        for(int t=0;t<x;t++)g*=p[i];
    }
    for(int i=3;i<5;i++)if(!((a.mask|b.mask)&(1<<i))&&2*g<=p[i])return false;
    return true;
}
long long aec=0,abc=0;
void print(const Z& z){for(int v:z.e)cout<<v<<' ';cout<<z.s<<' ';}
void check(const Z& a,const Z& e,const Z& f){
    if(qj==2&&abs(a.l)==1)return;
    if(a.k+e.k+f.k!=1 || a.l+e.l+f.l!=qj)return;
    if(!pair_ok(a,e)||!pair_ok(a,f)||!pair_ok(e,f))return;
    ++aec;
    for(const auto& b:odds){
        if(!(a.mask&b.mask)||!(b.mask&e.mask)||!(b.mask&f.mask))continue;
        ll v=(2*L+f.v-e.v-b.v)%L;
        if(!oq[v&T])continue;
        auto r=od.equal_range(v);
        for(auto i=r.first;i!=r.second;i++){
            const auto& c=i->second;
            if(b.mask>c.mask)continue;
            if(b.k+c.k+e.k-f.k||b.l+c.l+e.l-f.l)continue;
            if(qj==2&&(abs(b.l)==1||abs(c.l)==1)&&(b.e!=c.e||b.s!=c.s))continue;
            auto sq=[](int v){return v*v;};
            if(sq(a.k)+sq(b.k)+sq(c.k)+sq(e.k)+sq(f.k)>6)continue;
            if(sq(a.l)+sq(b.l)+sq(c.l)+sq(e.l)+sq(f.l)>qj*(Q-qj))continue;
            if(!pair_ok(a,b)||!pair_ok(a,c)||!pair_ok(b,c)||!pair_ok(b,e)||!pair_ok(b,f)||!pair_ok(c,e)||!pair_ok(c,f))continue;
            ++abc; print(a);print(e);print(f);print(b);print(c);cout<<'\n';
        }
    }
}
int main(int argc,char**argv){
    assert(argc==3);
    Q=p[4]=atoi(argv[1]);qj=atoi(argv[2]);
    if(Q==5) {
        assert(qj==1);
        p[2]=11;L/=5;H[2]=1;
    } else {
        assert((Q==11 && (qj==1||qj==2)) || (Q==13 && qj==1));
    }
    build();
    cerr<<"modulus "<<L<<" odds "<<odds.size()<<"\n";
    for(int a=2;a<32;a+=2)for(int e=1;e<32;e+=2)for(int f=e;f<32;f+=2){
        if(!(a&e)||!(a&f)||a&e&f)continue;
        int S[3]={a,e,f};
        vector<Z>* V[3]={&odd[a],&even[e],&even[f]};
        int x=0,y=1,z=2;
        if(V[x]->size()>V[z]->size())swap(x,z);
        if(V[y]->size()>V[z]->size())swap(y,z);
        const Z* t[3];
        for(const auto& b:*V[x])for(const auto& c:*V[y]){
            ll v=(2*L+1-b.v-c.v)%L;
            if(!(quick[v&T]>>S[z]&1))continue;
            auto r=all[S[z]].equal_range(v);
            for(auto it=r.first;it!=r.second;it++){
                t[x]=&b;t[y]=&c;t[z]=&it->second;
                check(*t[0],*t[1],*t[2]);
            }
        }
    }
    cerr<<"AEF "<<aec<<" AEFBC "<<abc<<"\n";
}
