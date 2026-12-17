// Check the base contribution to f16:cubic-moment and the
// denominator condition for orbits divisible by nine.
#ifdef NDEBUG
#error "Run with assertions enabled"
#endif
#include <cassert>
#include <cstdlib>
#include <sstream>
#include <iostream>
#include <string>
using namespace std;
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    string line;
    long long total=0,cubic=0,nonic=0,remaining=0;
    while(getline(cin,line)){
        istringstream in(line);
        int A,n,m[36]={},b[36]={};
        in>>A>>n;assert(in&&n>=1&&n<=35&&-8<=A&&A<=26);
        for(int i=0,a,k;i<n;i++){
            in>>a>>k>>m[i];assert(in&&abs(a)<=2&&1<=k&&k<=5&&1<=m[i]&&m[i]<=35);
        }
        // In true coordinates B/9 on nonvacuum indices is I-H',
        // where H' is the upper triangle of the reflected file.
        for(int i=0;i<n;i++)for(int j=i;j<n;j++){
            int u;in>>u;assert(in&&abs(u)<=3&&(m[i]*u)%m[j]==0);
            int v=m[i]*u/m[j];assert(abs(v)<=3);
            if(((i==j)-u)%3)b[j]+=m[i];
            if(i!=j&&v%3)b[i]+=m[j];
        }
        string tail;assert(!(in>>tail));
        bool fail3=false,fail9=false;
        for(int i=0;i<n;i++){
            if(m[i]==3&&b[i]!=0&&b[i]!=3)fail3=true;
            if(m[i]%9==0&&b[i])fail9=true;
        }
        total++;
        if(fail3)cubic++;
        else if(fail9)nonic++;
        else{cout<<line<<'\n';remaining++;}
    }
    cerr<<"records "<<total<<" cubic "<<cubic<<" nonic "<<nonic<<" retained "<<remaining<<endl;
    return cin.bad()||!cout?1:0;
}
