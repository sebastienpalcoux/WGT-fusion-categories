// Intersections with P_3 at dyadic valuation eight.
// Read the short shapes from shapes.dat and the two larger shapes
// from standard input (r16 1). Output is checked by spectral.py.
#define R16_LIBRARY
#include "r16.cpp"
int kind,nb,mask0;

// Store the span of selected columns of B - e I over the prime field.
struct Space {
  int p,e,a[10][10],piv[10],rk;
  void reduce(int *b)const {
    for(int t=0;t<rk;t++){
        int q=b[piv[t]];
        for(int i=0;i<n;i++)b[i]=(b[i]-q*a[t][i])%p;
    }
  }
  void build(int prime,int eig,int mask){
    p=prime;e=eig;rk=0;
    for(int j=0;j<n;j++)if(mask>>j&1) {
      int q[10];
      for(int i=0;i<n;i++) q[i]=B[i][j]-(i==j?e:0);
      reduce(q);
      int k=0;while(k<n && q[k]%p==0)k++;
      if(k==n)continue;
      int inv=1;while((q[k]*inv-1)%p)inv++;
      piv[rk]=k;
      for(int i=0;i<n;i++)a[rk][i]=q[i]*inv%p;
      rk++;
    }
  }
  bool member(int *y){
      int q[10];
      for(int i=0;i<n;i++)q[i]=y[i]-e*x[i];
      reduce(q);
      for(int i=0;i<n;i++)if(q[i]%p)return false;
      return true;
  }
};
Space S[2][3];
const int primes[2]={5,7};
int highmask[2],req[2],allow[2];
long long found;
bool eligible(int j,int p){
  // The only positions where ell may need a correction at p.
  return part[j]==3 && (abs(r[j])==3 || abs(r[j])==6 || r[j]%(35/p)==0);
}
// The residue sign of the vacuum coefficient is normalized to +1.
// Search ell on the selected subset. In the f=8 large shape,
// the final four coordinates form two moving pairs.
void trial2(int i,int cost) {
    if(cost>34)return;
    if(i<s){
        int j=chosen[i];
        if(n==8 && (j==5||j==7)){
            x[j]=x[j-1];
            trial2(i+1,cost+x[j]*x[j]);return;
        }
        int u=(r[j]-1)%3==0?1:-1;
        for(int b:{1,-2,4,-5}){
           x[j]=u*b;trial2(i+1,cost+b*b);
        }
        return;
    }
    searches++;
    int y[16];
    for(int i=0;i<n+m;i++){
        int a=0;
        for(int j=0;j<s;j++)a+=x[chosen[j]]*B[i][chosen[j]];
        if(part[i]==9 && a)return;
        y[i]=a;
    }
    small++;
    for(int t=1;t>=0;t--){
        int valid=0;
        for(int b:{0,1,2})if(S[t][b].member(y))valid|=1<<b;
        if(!(valid&3)||((req[t]&valid)!=req[t]))return;
        allow[t]=valid;
    }
    found++;

    int hole= (mask0&hole5?1:0)+(mask0&hole7?2:0);
    int ok[2]={0,0},okx[2]={0,0};
    for(int e:{0,1}){
        int l=e?-2:4;
        int a=35,b=35;
        for(int i=0;i<n;i++){
            int u=0;
            for(int j=0;j<s;j++)u+=B[i][chosen[j]]*r[chosen[j]];
            a=gcd(a,u-(mask0>>i&1)*l*r[i]);
            b=gcd(b,y[i]-l*x[i]);
        }
        ok[e]=a;okx[e]=b;
    }
    printf("%d %d %d %d %d %d %d %d %d %d %d %d %d %d %d",kind,hole,lam,cost,req[0],allow[0],req[1],allow[1],ok[0],ok[1],okx[0],okx[1],nb,mask0,n);
    for(int j=0;j<n;j++)printf(" %d",x[j]);
    printf("\n");
}
// Transport of d_{P_3} and of the dyadically neutral list.
void test2(int mask) {
    s=0;
    for(int i=0;i<n;i++){
       x[i]=0;
       if(mask>>i&1)chosen[s++]=i;
    }
    int u[16];
    for(int j=0;j<n+m;j++){
        u[j]=0;
        for(int k=0;k<s;k++)u[j]+=B[j][chosen[k]]*r[chosen[k]];
        if(u[j]%part[j])return;
    }
    int j0=chosen[0];
    lam=(u[j0]*r[j0]%3+3)%3;
    int mu=v[j0]*r[j0]%3;
    for(int k=0;k<s;k++){
        int j=chosen[k];
        if((u[j]-lam*r[j])%3||(v[j]-mu*r[j])%3)return;
    }
    ++passes;
    trial2(0,0);
}
// Masks use 1,2,4 for the eigenvalues 4,-2,0 of B.
void run2(){
    maskLow=hole5=hole7=0;
    for(int i=0;i<n+m;i++){
        part[i]=gcd(9,r[i]);if(i>=n)continue;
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
    for(int t=0;t<2;t++){
        int p=primes[t];
        highmask[t]=req[t]=0;
        if((n==8&&r[n+2]%p)||((kind==5||kind==14)&&r[n]%p))req[t]|=4;
        for(int i=0;i<n;i++){
            if((v[i]-4*r[i])%p)req[t]|=2;
            if((v[i]+2*r[i])%p)req[t]|=1;
            if(eligible(i,p))highmask[t]|=1<<i;
        }
        int ee[3]={4,-2,0};
        for(int j=0;j<3;j++)S[t][j].build(p,ee[j],highmask[t]);
    }
    for(int mask=maskLow;mask;mask=(mask-1)&maskLow){
        if(!(mask&(hole5|hole7)))continue;
        if(n==8 && ((((mask>>4)^(mask>>5))&1)||(((mask>>6)^(mask>>7))&1)))continue;
        ++subsets;
        mask0=mask;test2(mask);
    }
}
int main(){
    int h;
    FILE *mfile=fopen("shapes.dat","r");assert(mfile);
    while(fscanf(mfile,"%d%d%d",&kind,&n,&m)==3){
        assert(n>0 && n<=10 && m>=0 && n+m<=16);
        nb++;
        for(int i=0;i<n+m;i++)assert(fscanf(mfile,"%d",r+i)==1);
        for(int i=0;i<n+m;i++)for(int j=0;j<n;j++)assert(fscanf(mfile,"%d",&B[i][j])==1);
        run2();
    }
    fclose(mfile);
    int last=0;
    while(scanf("%d",&h)==1){
        assert(h==8||h==10);
        if(last!=h){fillB(h);last=h;}
        kind=20+n;nb++;
        for(int i=0;i<n+m;i++)assert(scanf("%d",r+i)==1);
        run2();
    }
    fprintf(stderr,"spectral totals %lld %lld %lld %lld %lld %lld\n",total,subsets,passes,searches,small,found);
}
