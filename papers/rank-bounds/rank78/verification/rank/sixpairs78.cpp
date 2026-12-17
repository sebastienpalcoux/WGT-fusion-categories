// Initial modular stages of sq:sixpairs78.
// For a previous modulus H, lift each odd triple modulo L=H*Q.
// Every allowed odd entry and doubled even entry is stored by
// its residue modulo H and its remaining digit in [0,Q).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
using I=int64_t;
using Row=array<I,3>;
I mod(I x,I y){x%=y;return x<0?x+y:x;}
I periodMod(int n){
    if(n==1)return 1;
    if(n==12)return 65520;
    if(n==48)return 4455360;
    if(n==60)return 6814407600LL;
    if(n==144)return 685933859520LL;
    assert(false);return 0;
}
I twice(const Row&r,int i,I L){
    return mod(r[i]-r[(i+1)%3]-r[(i+2)%3]-1,L);
}
struct Mask{
    vector<uint64_t>bits;
    size_t n=0;
    void put(int i,int size){
        if(bits.empty())bits.resize((size+63)/64);
        if(!get(i))++n;
        bits[i/64]|=uint64_t(1)<<(i%64);
    }
    bool get(int i)const{
        return !bits.empty() && ((bits[i/64]>>(i%64))&1);
    }
};
struct Lift{
    int p,q,s,m,n;
    I L,H;
    int Q;
    vector<int> A;
    vector<Row> rows;
    unordered_map<I,vector<int>> O[3];
    unordered_map<I,Mask> E[3];
    int exponent(int r)const{
       I b=L;int h=0;
       while(b%r==0){b/=r;h++;}
       return h;
    }
    // Enumerate positive powers of a base, optionally including exponent
    // zero. Check the period after the exact initial range.
    void append(vector<I>&V,int r,bool zero,bool onlyodd)const{
       int e=exponent(r);
       I a=1;for(int j=0;j<e;++j)a=a*r%L;
       I b=a;for(int j=0;j<n;++j)b=b*r%L;
       assert(a==b && n%2==0);
       vector<I> T;
       for(I c:V){
          if(zero)T.push_back(c);
          for(int i=1;i<n+max(e,1);++i){
             c=c*r%L;
             if(!onlyodd || i%2)T.push_back(c);
          }
       }
       sort(T.begin(),T.end());T.erase(unique(T.begin(),T.end()),T.end());V.swap(T);
    }
    // d is the prime matched to the current position. The unmatched
    // prime m is optional, except on odd terms missing 3, p or q
    // when both remaining primes of this set must be present.
    void collect(int i,bool even){
       int d=A[i];
       vector<I> V={1,L-1};
       for(int r:{3,p,q})if(r!=d){
          bool zero=(m==r && (even || d==s));
          bool odd=(!even && d!=s && r>2*s);
          append(V,r,zero,odd);
       }
       if(s!=d){
          size_t l=V.size();
          for(size_t a=0;a<l;++a){
             if(m==s)V.push_back(V[a]*s%L);
             else V[a]=V[a]*s%L;
          }
       }
       unordered_set<I> wanted;
       for(auto &a:rows)wanted.insert(even?twice(a,i,H):a[i]);
       auto add=[&](I c){
          if(L%d==0 && c%d!=d-1)return;
          if(L%s==0){
              int e=(c+s/2)%s-s/2;if(e*e>s-3)return;
          }
          I x=(even?2*c:c)%L;
          if(!wanted.count(x%H))return;
          if(even)E[i][x%H].put(x/H,Q);
          else O[i][x%H].push_back(x/H);
       };
       if(even){
          I b=1;for(int t=0;t<n;++t)b=b*2%L;
          assert(b%(L>>exponent(2))==1);
          for(I c:V)for(int j=1;j<n+exponent(2);++j){c=c*2%L;add(c);}
       }else{
          for(I c:V)add(c);
          for(auto &u:O[i]){
             auto &a=u.second;sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());
          }
       }
    }
    void run(int next){
        H=L;n=next;L=periodMod(n);
        assert(L%H==0 && L/H<10000000);Q=L/H;
        for(int i=0;i<3;i++){
            O[i].clear();E[i].clear();collect(i,false);collect(i,true);
        }
        vector<Row> out;
        uint64_t count=0;
        for(auto &r:rows){
            vector<int>*o[3];Mask*e[3];int a[3];
            int pick=0;
            for(int i=0;i<3;i++){
                o[i]=&O[i][r[i]];e[i]=&E[i][twice(r,i,H)];
                if(e[i]->n<e[pick]->n)pick=i;
                // a[i] is the carry for 2*e_i=a_i-a_j-a_k-1, adjusted
                // by a multiple of Q so subsequent remainders are positive.
                I t=r[i]-r[(i+1)%3]-r[(i+2)%3]-1;
                a[i]=(t-twice(r,i,H))/H+3*Q;
            }
            if(!e[pick]->n)continue;
            int x=pick,y=(x+1)%3,z=(x+2)%3;
            count+=o[x]->size()*o[y]->size()*o[z]->size();
            for(int u:*o[x])for(int v:*o[y]){
                int b=(a[x]+u-v)%Q;
                for(int w:*o[z]){
                    int j=b-w;if(j<0)j+=Q;
                    if(!e[x]->get(j))continue;
                    if(!e[y]->get((a[y]+v-u-w)%Q))continue;
                    if(!e[z]->get((a[z]+w-u-v)%Q))continue;
                    Row R=r;R[x]+=u*H;R[y]+=v*H;R[z]+=w*H;
                    out.push_back(R);
                }
            }
        }
        cout<<"C "<<p<<" "<<q<<" "<<s<<" "<<m<<" "<<n<<" "<<count<<" "<<out.size()<<endl;
        rows.swap(out);
    }
    void test(int r,int t,int b,int skip){
       p=r;q=t;s=b;m=skip;A.clear();
       for(int u:{3,p,q,s})if(u!=m)A.push_back(u);
       assert(A.size()==3);
       rows={{0,0,0}};L=1;
       run(12);
       if(rows.size())run(q==17?48:60);
       if(n==48 && rows.size())run(144);
       for(int i=0;i<int(rows.size());i++){
          cout<<"R "<<p<<" "<<q<<" "<<s<<" "<<m<<" "<<n<<" ";for(auto v:rows[i])cout<<v<<" ";cout<<endl;
       }
    }
};
int main(){
    for(int m:{3,5,13,7})Lift().test(5,13,7,m);
    for(int m:{3,11,13,5})Lift().test(11,13,5,m);
    for(int m:{3,7,17,5})Lift().test(7,17,5,m);
}
