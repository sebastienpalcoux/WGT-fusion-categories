// Necessary degree tests when there are seven or more low orbits.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
vector<int> low,high;
int x[9]={},countlists=0;
bool principal,oriented;
void enumerate(int pos,int first,int sum,long long squares){
    if(pos==9){
        if(sum%27) return;
        bool small=false,freeLow=false;
        for(int a:x){
             if(a%8)small=true;
             if(a%5)freeLow=true;
        }
        if(!small || !freeLow)return;
        for(int h:high){
            if(sum%(27*h) || (squares+9LL*h*h)%81)continue;
            if(oriented && (sum-9*h)%35 && (sum+9*h)%35)continue;
            ++countlists;
            for(int v:x)cout<<v<<" ";
            cout<<h<<"\n";
        }
        return;
    }
    for(int i=first;i<int(low.size());i++){
        int a=x[pos]=low[i];
        enumerate(pos+1,i,sum+a,squares+1LL*a*a);
    }
}
int main(int argc,char **argv){
    assert(argc==2);
    string mode=argv[1];
    principal=mode=="principal";oriented=mode=="oriented";
    assert(principal || oriented || mode=="both");
    for(int a=4;a<=4000;a++)if(4000%a==0)low.push_back(a%3==1?a:-a);
    high.push_back(4);
    assert(low.size()==22);
    reverse(low.begin(),low.end());
    if(principal)x[0]=1;
    enumerate(int(principal),0,int(principal),int(principal));
    cerr<<"Seven or more low orbits, degree lists "<<countlists<<"\n";

}
