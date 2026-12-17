
#include <bits/stdc++.h>
using namespace std;
typedef long long ll; using U=uint64_t;
int A[8][8],F[8][8],r,t,id,a[8],h[8],z[8],xh[8],fa[8],B[8][8],D[8][9],R[8];
vector<int> low,high,opts[2][176401];
ll count0,count1,count2,count3;
struct V{int v[8];int sum;int f[8];};
static constexpr int P=1<<19;
struct Item{int next,code;U hash;};
int head[P]; Item items[331778];
// Hash all necessary matching conditions. Any collision is checked in full.
static U hashv(const V &x,int sign,int goal) {
    U q=(sign*x.sum+goal+560*512)%560;
    for(int i=0;i<8;i++)q=(q*0x9e3779b97f4a7c13ULL+ (x.v[i]*sign+1120*100000+(sign==1?0:D[i][8]))%1120);
    for(int j=1;j<r;j++){
        int a=x.f[j]*sign;
        q=q*1231+((a+(sign==1?0:4*(1-R[j]))+16*4000)%(8+8*R[j]));
    }
    return q;
}
void decode(int code,int b){
    for(int i=b+3;i>=b;i--){a[i]=low[code%24];code/=24;}
}
bool bare;
void test(int j){
    if(j<r){
        
        for(int k:opts[R[j]][fa[j]+88200]){
            h[j]=k;xh[j]=(fa[j]-4*k*(1-R[j]))/16;
            if(bare && R[j]==1){int b=4*xh[j]-k;if (!b||b%35||3675%b)continue;}
            test(j+1);
        }
        return;
    }
    count1++;
    int q=h[0]%5?5:7;
    bool contact=false;
    for(int x:a)contact|=x%q!=0;
    if(!contact)return;
    for(int i=0;i<8;i++){
        int l=0;
        for(int x=0;x<8;x++)l+=B[i][x]*a[x];
        for(int x=0;x<r;x++)l+=4*F[x][i]*h[x];
        if(l%(32*a[i])||(l-4*a[i])%35)return;
        z[i]=l/32;
    }
    count2++;
    // Check Bz=r on the first eight rows as a consistency check.
    for(int i=0;i<8;i++){
        int v=0;
        for(int j=0;j<8;j++)v+=(A[i][j]+2*(i==j))*z[j];
        for(int j=0;j<r;j++)v+=2*F[j][i]*xh[j];
        assert(a[i]==v);
    }
    cout<<id;
    for(int x:a)cout<<' '<<x;
    for(int i=0;i<r;i++)cout<<' '<<2*h[i];
    cout<<'\n';
}
void candidates(int c1,int c2,int y){
    count0++;
    decode(c1,0);decode(c2,4);
    for(int j=0;j<r;j++){
        fa[j]=0;
        for(int i=0;i<8;i++)fa[j]+=F[j][i]*a[i];
        if(opts[R[j]][fa[j]+88200].empty())return;
    }
    if((fa[0]-4*y*(1-R[0]))%(16*y)||(fa[0]-4*y*(2-R[0]))%35)return;
    h[0]=y;xh[0]=(fa[0]-4*y*(1-R[0]))/16;
    if(bare){int b=4*xh[0]-y;if (!b||b%35||3675%b)return;}
    test(1);
}
int crt(int x,int y,int p=16){for(int i=0;i<35*p;i++)if((i-x)%p==0&&(i-y)%35==0)return i;assert(false);}
void run(){
    count0=count1=count2=count3=0;
    bare=R[0]==1&&r>=5;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++){
        B[i][j]=A[i][j]-2*(i==j);
    }
    memset(head,-1,sizeof head);
    int goals[4]={5,7,25,49};
    int residues[4];for(int i=0;i<4;i++)residues[i]=crt(4*(1-R[0])*goals[i],4*(2-R[0])*goals[i]);
    for(int b:{0,4}){
        int code=0;
        for(int x:low)for(int y:low)for(int p:low)for(int q:low){
            V v{};v.sum=x+y+p+q;
            for(int j=0;j<8;j++)v.v[j]=x*D[j][b]+y*D[j][b+1]+p*D[j][b+2]+q*D[j][b+3];
            for(int j=1;j<r;j++)v.f[j]=x*F[j][b]+y*F[j][b+1]+p*F[j][b+2]+q*F[j][b+3];
            if(!b){
                U h0=hashv(v,1,0);int k=(h0^(h0>>29))&(P-1);
                items[code]={head[k],code,h0};head[k]=code;
            }else{
                for(int s=0;s<4;s++){
                    U h0=hashv(v,-1,residues[s]);int k=(h0^(h0>>29))&(P-1);
                    for(int j=head[k];j>=0;j=items[j].next)if(items[j].hash==h0)candidates(items[j].code,code,goals[s]);
                }
            }
            code++;
        }
    }
    cerr<<id<<' '<<r<<' '<<t<<"  "<<count0<<' '<<count1<<' '<<count2<<endl;
}
int main(){
    for(int i=-3675;i<=3675;i++)if(abs(i)>1&&3675%i==0){
        high.push_back(i);
        if(abs(i)>9&&abs(i)!=25&&abs(i)!=49)low.push_back(i);
    }
    assert(low.size()==24);
    for(int k:high)for(int f=-88200;f<=88200;f++)if((f-4*k)%(16*k)==0 && (f-8*k)%35==0)opts[0][f+88200].push_back(k);
    for(int k:high)for(int f=-88200;f<=88200;f++)if(f%(16*k)==0 && (f-4*k)%35==0)opts[1][f+88200].push_back(k);

    while(cin>>id>>r>>t){
        for(int j=0;j<r;j++)cin>>R[j];
        for(int j=0;j<r;j++)for(int i=0;i<8;i++)cin>>F[j][i];
        for(auto &row:A)for(int &i:row)cin>>i;
        for(auto &row:D)for(int &i:row)cin>>i;
        run();cout<<flush;
    }
}

