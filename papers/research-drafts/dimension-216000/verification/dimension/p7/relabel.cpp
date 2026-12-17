// Equal fixed-position systems up to permutation of the lower orbits,
// signed permutations of the upper axes preserving the four rows of F,
// and overall sign. We keep a representative whenever the keys differ.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
constexpr int N=16;
using Row=array<int,N>;
using Key=vector<int>;
struct Relabel{
    int n;
    int w[N]{},Q[N][N]{},H[N][N]{},order[N]{},ori[N]{};
    Row lower[N];
    set<Key> seen;
    int total=0,checked=0,retained=0;
    bool possible(){
        int tr=0,top=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int q=(i==j?16:0);
            for(int k=0;k<n;k++)q-=Q[i][k]*Q[k][j];
            H[i][j]=q;
            if((q*w[i])%2)return false;
            if(i==j){tr+=q;if(i<3)top+=q;}
        }
        return tr>0 && top>=tr/8;
    }
    int elt(int i,int j,int s){
        return s*ori[order[i]]*ori[order[j]]*Q[order[i]][order[j]];
    }
    Key canonical(){
        Key best;
        for(int i=0;i<3;i++)order[i]=i;
        do{
            for(int a:{-1,1})for(int b:{-1,1})for(int sign:{-1,1}){
                ori[0]=a;ori[1]=b;ori[2]=a*b;
                Key key;key.reserve(n*n+n);
                for(int i=0;i<3;i++)for(int j=0;j<3;j++)key.push_back(elt(i,j,sign));
                if(!best.empty()&&key>best)continue;
                for(int i=3;i<n;i++){
                    order[i]=i;ori[i]=1;
                    for(int j=0;j<3;j++)if(elt(i,j,sign)){
                        if(elt(i,j,sign)<0)ori[i]=-1;
                        break;
                    }
                    lower[i].fill(0);
                    lower[i][0]=w[i];
                    for(int j=0;j<3;j++)lower[i][j+1]=elt(i,j,sign);
                    lower[i][4]=elt(i,i,sign);
                }
                for(int i=3;i<n;i++){
                    for(int j=3;j<n;j++)lower[i][j+2]=elt(i,j,sign);
                    sort(lower[i].begin()+5,lower[i].begin()+n+2);
                }
                stable_sort(order+3,order+n,[&](int i,int j){return lower[i]<lower[j];});
                for(int i=3;i<n;i++){
                    key.push_back(w[order[i]]);
                    for(int j=0;j<n;j++)key.push_back(elt(i,j,sign));
                }
                if(best.empty()||key<best)best=key;
            }
        }while(next_permutation(order,order+3));
        return best;
    }
    void run(){
        int a=0;
        while(cin>>a>>n){
            ++total;
            assert(a==3&&n<=N-2);
            for(int i=0;i<n;i++)cin>>w[i];
            for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>Q[i][j];
            assert(cin);
            if(!possible())continue;
            ++checked;
            if(!seen.insert(canonical()).second)continue;
            ++retained;
            cout<<a<<' '<<n;
            for(int i=0;i<n;i++)cout<<' '<<w[i];
            for(int i=0;i<n;i++)for(int j=0;j<n;j++)cout<<' '<<Q[i][j];
            cout<<'\n';
        }
        cerr<<"Fixed systems "<<total<<' '<<checked<<' '<<retained<<'\n';
    }
};
int main(){Relabel t;t.run();}
