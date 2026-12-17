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
        if(!principal){
            bool small=false,A=false,B=false;
            for(int a:x){
                if(a%4)small=true;
                if(a%7)A=true;
                if(a%5)B=true;
            }
            if(!small || (oriented ? !(A||B) : !(A&&B)))return;
        }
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
    for(int a=2;a<=9800;a++){
        if(9800%a || (!principal && !(a%8))) continue;
        int v=(a%3==1?a:-a);
        bool mixed=(a%2==0)+(a%5==0)+(a%7==0)>=2;
        if(mixed && a!=10 && a!=50 && (principal||(a!=14 && a!=98)))
            low.push_back(v);
        if(principal ? mixed :
           (a>2 && a%4 && a%35 && (oriented||a%5)))
            high.push_back(v);
    }
    assert(low.size()==(principal?26:16));
    assert(high.size()==(principal?28:(oriented?8:4)));
    reverse(low.begin(),low.end());
    if(principal)x[0]=1;
    enumerate(int(principal),0,int(principal),int(principal));
    cerr<<"Seven or more low orbits, degree lists "<<countlists<<"\n";
    assert(countlists==(principal?40394:(oriented?5516:123)));
}
