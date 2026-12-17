// Period 36 seed for joined713.py, adapted from seven711.cpp.
// Six signed degrees. Three distinguished supports, three further positions.
#include <algorithm>
#include <cassert>
#include <array>
#include <iostream>
#include <numeric>
#include <unordered_map>
#include <vector>
using namespace std;
using ll=long long;
constexpr ll L=10087262640;
struct T {int z,x,y; ll r;};
vector<T>a;
using tri=array<int,3>;
using answer=array<int,6>;
int main(){
    int n=36,e=4,f=3;
    unordered_map<ll,vector<tri>> low;
    vector<int> W,Y,Z;
    for(int z:{1,13}){
        for(int x=0;x<n+e;++x) for(int y=0;y<n+f;++y){
            if(!x&&!y)continue;
            if(z==1 && (x<3||y<2))continue;
            if(z==13 && ((!x&&y<2)||(!y&&x<2)))continue;
            ll d=z;
            for(int i=0;i<x;i++) d=(d*2)%L;
            for(int i=0;i<y;i++) d=(d*3)%L;
            if(d%7!=1&&d%7!=6)continue;
            ll r=(d%7==1?L-d:d);
            int t=a.size();a.push_back({z,x,y,r});
            if(z==1)Z.push_back(t);
            if(!x)Y.push_back(t);
            if(!y)W.push_back(t);
        }
    }
    for(int i:W)for(int j:Y)for(int k:Z)
        low[(a[i].r+a[j].r+a[k].r)%L].push_back({i,j,k});
    int count=0;
    for(int i=0;i<int(a.size());++i)for(int j=i;j<int(a.size());++j)
        for(int k=j;k<int(a.size());++k){
            if((a[i].r+a[j].r+a[k].r)%2)continue;
            ll u=(3*L+1-a[i].r-a[j].r-a[k].r)%L;
            auto it=low.find(u);
            if(it==low.end())continue;
            for(auto [w,y,z]:it->second){
                bool ok=true;
                for(int t: {i,j,k})if((!a[t].y&&t<w)||(!a[t].x&&t<y)||(a[t].z==1&&t<z))ok=false;
                if(!ok)continue;
                answer A={w,y,z,i,j,k};
                sort(A.begin(),A.end());
                ++count;
                for(int t:A)cout<<a[t].z<<" "<<a[t].x<<" "<<a[t].y<<" ";
                cout<<"\n";
            }
        }
    cerr<<W.size()<<" "<<Y.size()<<" "<<Z.size()<<" "<<a.size()<<" "<<count<<"\n";
}
