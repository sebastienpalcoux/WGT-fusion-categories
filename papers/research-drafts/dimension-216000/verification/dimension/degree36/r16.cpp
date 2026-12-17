// Dyadic blocks of rank sixteen with eight or ten neutral positions.
// Input is the output of r16.py. All local degrees are divided by four.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
constexpr int M=11025;
constexpr int E[10][2]={{1,2},{1,3},{1,4},{1,5},{2,3},{2,4},{2,5},{3,4},{3,5},{4,5}};
vector<int> divs,act,opts[6*M+1];
struct allowed {int residue,other;};
vector<allowed> permitted[M+1];
long long total,subsets,passes,small,searches,span,unresolved;
int n,m,B[16][10],r[16],v[16],part[16],high[10],countHigh,maskLow,hole5,hole7;
int chosen[10],s,lam,commonMod,x[10],z[6];
vector<int> correction[10];

void fillB(int f) {
    n=f;
    m=n==10?6:3; // distinct active rows, up to signs
    if (n==10) {
        for(int i=0;i<6;i++)for(int j=0;j<10;j++)
            B[n+i][j]=(i==0||i==E[j][0]||i==E[j][1])?1:-1;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=0;for(int a=0;a<m;a++)k+=B[n+a][i]*B[n+a][j];
            B[i][j]=(i==j?4:0)-k/2;
        }
    } else {
        constexpr int L[11][8]={
            {1,1,1,1,1,1,1,1},  {1,1,1,1,-1,-1,-1,-1},
            {1,1,1,1,-1,-1,1,1},{1,1,1,1,1,1,-1,-1},
            {1,-1,-1,1,1,1,0,0},{1,-1,-1,1,1,1,0,0},
            {1,-1,1,-1,0,0,1,1},{1,-1,1,-1,0,0,1,1},
            {1,-1,-1,1,-1,-1,0,0},{1,-1,1,-1,0,0,-1,-1},
            {1,1,-1,-1,0,0,0,0}};
        for(int i=0;i<n+m;i++)for(int j=0;j<n;j++)B[i][j]=L[i][j];
    }
}

// Span of the active part of the high columns, modulo five or seven.
struct basis {
    int p,rk,rows[6][6],piv[6];
    void reduce(int *y) const {
        for(int i=0;i<rk;i++){
            int a=y[piv[i]];for(int k=0;k<m;k++)y[k]=(y[k]-a*rows[i][k])%p;
        }
    }
    bool contains(const int *v0) const {
        int y[6];
        for(int k=0;k<m;k++)y[k]=v0[k]%p;
        reduce(y);
        for(int k=0;k<m;k++)if(y[k])return false;
        return true;
    }
    void build(int prime) {
        p=prime;rk=0;
        for(int j=0;j<countHigh && rk<m;j++){
            int y[6];for(int k=0;k<m;k++)y[k]=B[n+k][high[j]];
            reduce(y);
            int i=0;while(i<m && !y[i])i++;
            if(i==m)continue;
            int inv=1;while((inv*y[i]-1)%p)inv++;
            for(int k=0;k<m;k++)rows[rk][k]=(inv*y[k])%p;
            piv[rk++]=i;
        }
    }
} b5,b7;

bool consistent(int i) {
    if(i==countHigh){
        for(int k=0;k<m;k++)if(z[k]%35)return false;
        return true;
    }
    for(int a:correction[i]) {
        for(int k=0;k<m;k++)z[k]+=a*B[n+k][high[i]];
        bool ok=consistent(i+1);
        for(int k=0;k<m;k++)z[k]-=a*B[n+k][high[i]];
        if(ok)return true;
    }
    return false;
}

// Enumerate signed ternary vacuum entries on the selected neutral labels.
void trial(int i,int cost,int sign) {
    if(cost>35)return;
    if(i<s){
        int j=chosen[i];
        if(n==8 && (j==5 || j==7)){
            x[i]=x[i-1];
            trial(i+1,cost+x[i]*x[i],sign);
            return;
        }
        int h=((r[j]-1)%3==0?1:-1)*sign;
        for(int a:{1,-2,4,-5}){
            x[i]=a*h;
            trial(i+1,cost+a*a,sign);
        }
        return;
    }
    bool fixed=true;
    for(int k=0;k<m;k++){
        z[k]=0;
        for(int j=0;j<s;j++)z[k]+=x[j]*B[n+k][chosen[j]];
        if(part[n+k]==9 && z[k])return;
        if(z[k])fixed=false;
    }
    for(int k=0;k<n;k++)if(part[k]==9){
        int a=0;for(int j=0;j<s;j++)a+=x[j]*B[k][chosen[j]];
        if(a)return;
    }
    if(fixed && lam==1 && (commonMod%7==0||cost>=8))return;
    if(!b5.contains(z)||!b7.contains(z))return;
    ++span;
    if(!consistent(0))return;
    ++unresolved;
    if(unresolved<=5){
        printf("unresolved, lambda %d gcd %d cost %d\n",lam,commonMod,cost);
        for(int j=0;j<n+m;j++)printf("%d ",r[j]);
        for(int j=0;j<s;j++)printf("[%d:%d] ",chosen[j],x[j]);
        printf("\n");
    }
}
void test(int mask) {
    s=0;
    for(int i=0;i<n;i++)if(mask>>i&1)chosen[s++]=i;
    int u[16];
    commonMod=35;
    for(int j=0;j<n+m;j++){
        u[j]=0;
        for(int k=0;k<s;k++)u[j]+=B[j][chosen[k]]*r[chosen[k]];
        if(u[j]%part[j])return;
        commonMod=gcd(commonMod,u[j]-4*r[j]*(mask>>j&1));
    }
    int j0=chosen[0];
    lam=(u[j0]*r[j0]%3+3)%3;
    int mu=v[j0]*r[j0]%3;
    for(int k=0;k<s;k++){
        int j=chosen[k];
        if((u[j]-lam*r[j])%3||(v[j]-mu*r[j])%3)return;
    }
    ++passes;
    if(lam!=1 && !(mask&hole7))return; // will use lambda obtained from a seven-free label
    if(lam==1 && commonMod==35)return;
    if(!countHigh && (commonMod%7==0 || s>=8)){
        ++small;return; // the row norm bound gives V ell = ell directly
    }
    ++searches;
    trial(0,0,1);trial(0,0,-1);
}

int outputMultiple=0;
void run(){
    if(outputMultiple){
        printf("%d",n);
        for(int i=0;i<n+m;i++)printf(" %d",r[i]);
        printf("\n");return;
    }
    maskLow=hole5=hole7=countHigh=0;
    for(int i=0;i<n+m;i++){
        part[i]=gcd(9,r[i]);
        if(i>=n)continue;
        if(part[i]==3)high[countHigh++]=i;
        if(part[i]!=1)continue;
        maskLow|=1<<i;
        if(r[i]%5)hole5|=1<<i;
        if(r[i]%7)hole7|=1<<i;
    }
    if(!hole5&&!hole7)return;
    ++total;
    for(int i=0;i<n;i++){
        v[i]=0;for(int j=0;j<n;j++)v[i]+=B[i][j]*r[j];
    }
    b5.build(5);b7.build(7);
    for(int i=0;i<countHigh;i++){
        int j=high[i];
        set<int> opts0={0};
        for(auto p:permitted[abs(r[j])]){
            bool ok=p.other==0;
            for(int h=0;h<n;h++)if(h!=j&&abs(r[h])==p.other)ok=true;
            if(ok)opts0.insert(r[j]>0?p.residue:-p.residue);
        }
        correction[i].assign(opts0.begin(),opts0.end());
    }
    for(int mask=maskLow;mask;mask=(mask-1)&maskLow){
        if(!(mask&(hole5|hole7)))continue;
        if(n==8 && ((((mask>>4)^(mask>>5))&1)||(((mask>>6)^(mask>>7))&1)))continue;
        ++subsets;
        test(mask);
    }
}


// Eight neutral positions, with two moving pairs.
bool admissible(int q,int a){
    return abs(a)>1 && M%a==0 && q%a==0 && (q/a+1)%4==0;
}
void eight(){
    for(int a:act)if(a>0)for(int b:act)if(b>=a)for(int c:act){
        r[8]=a;r[9]=b;r[10]=c;
        int q[4];
        for(int i=0;i<4;i++)q[i]=a*B[8][i]+b*B[9][i]+c*B[10][i];
        for(int x:opts[3*M-a])for(int y:opts[3*M-b]){
            r[4]=r[5]=x;r[6]=r[7]=y;
            for(int z0:opts[3*M+q[0]]){
                r[0]=z0;
                bool ok=true;
                for(int i=1;i<4;i++){
                    r[i]=z0+((x-a)*(B[8][i]-1)+(y-b)*(B[9][i]-1))/2;
                    if(!admissible(q[i],r[i])){ok=false;break;}
                }
                if(ok)run();
            }
        }
    }
}

// Ten neutral positions, indexed by edges on vertices 1,...,5.
void ten(){
    int q[10]={};
    auto t=r+10;
    for(int i=0;i<n;i++){
        q[i]=t[0]+t[E[i][0]]+t[E[i][1]];
        if(opts[q[i]+3*M].empty())return;
    }
    for(int a:opts[q[0]+3*M])for(int b:opts[q[1]+3*M])for(int c:opts[q[2]+3*M]){
        int d=-t[0]-t[1]-a-b-c;
        if(!admissible(q[3],d))continue;
        for(int e:opts[q[4]+3*M])for(int f:opts[q[5]+3*M]){
            int g=-t[0]-t[2]-a-e-f;
            if(!admissible(q[6],g))continue;
            int u=-t[0]-t[3]-b-e;
            int v0=-t[0]-t[4]-c-f;
            int w=-t[0]-t[5]-d-g;
            assert((u+v0-w)%2==0);
            int h=(u+v0-w)/2;
            if(!admissible(q[7],h)||!admissible(q[8],u-h)||!admissible(q[9],v0-h))continue;
            r[0]=a;r[1]=b;r[2]=c;r[3]=d;r[4]=e;r[5]=f;r[6]=g;
            r[7]=h;r[8]=u-h;r[9]=v0-h;
            run();
        }
    }
}
void six(int i,int lo,int sum){
    auto t=r+10;
    if(i==5){
        if(sum && M%sum==0 && sum%(outputMultiple?outputMultiple:35)==0 && -sum>=t[4] && t[0]>=sum){
            t[5]=-sum;ten();
        }
        return;
    }
    for(int j=lo;j<int(act.size());j++){
        if(sum+(6-i)*act[j]>0)break;
        t[i]=act[j];six(i+1,j,sum+t[i]);
    }
}
#ifndef R16_LIBRARY
int main(int argc,char **argv){
    if(argc>1){
        outputMultiple=atoi(argv[1]);
        if(outputMultiple!=1 && outputMultiple!=315 && outputMultiple!=1575 && outputMultiple!=2205)return 2;
    }
    int h,b,o;
    while(!outputMultiple && scanf("%d%d%d",&h,&b,&o)==3){
        if(h<1||h>M||b<1||b>=35||o<0||o>M)return 2;
        permitted[h].push_back({b,o});
    }
    if(!outputMultiple && permitted[147].empty())return 3;
    for(int i=-M;i<=M;i++)if(abs(i)>1 && M%i==0){
        divs.push_back(i);if(i%(outputMultiple?outputMultiple:35)==0)act.push_back(i);
    }
    for(int q=-3*M;q<=3*M;q++)if(q%2)for(int a:divs)
        if(admissible(q,a))opts[q+3*M].push_back(a);
    for(int size:{8,10}){
        total=subsets=passes=small=searches=span=unresolved=0;
        fillB(size);
        if(size==8)eight();else six(0,0,0);
        if(!outputMultiple)printf("n%d: %lld %lld %lld %lld %lld %lld %lld\n",
            size,total,subsets,passes,small,searches,span,unresolved);
        if(unresolved)return 1;
    }
}

#endif
