#include <algorithm>
#include <iostream>
#include <array>
#include <vector>
#include <sstream>
#include <fstream>
#include <map>
#include <set>
#include <numeric>
#include <cassert>
using namespace std;
// This file is intended for a GNU C++17 compiler with assertions enabled.
// The only output rows are for the final factor test:
// input number, available columns, internal nodes, survival flag.
constexpr int N=16;
bool uniform_case=false;
using row=array<int,N>;
using mat=array<row,N>;
int mod(int x){return (x%5+5)%5;}
int dy(int x){return x&-x;}
int dot(row a,row x,int n){int z=0;for(int j=0;j<n;j++)z+=a[j]*x[j];return z;}
long long counts[20]={};
struct Column{
    row q,eval;
    int degree,t;
};
// q_i = 2v_i/g_i.  eval is the row v^T M_0.
// Columns with even q can be counted individually. When q has an
// odd entry, choose units of two labels. Actual orbits need not split.
struct Phase{
    int n,r,sg; bool tame=false;
    row m,g,a;
    mat A,G;
    vector<Column> choices;
    static int red(int v){return (v%101+101)%101;}
    row q{},idx{},piv{},order{};
    mat B{};
    int nn;
    vector<int> values[N];

    int ip(const row &u,const row &v) const{
        int a=0;
        for(int j=0;j<n;j++)a+=m[j]*g[j]*g[j]*u[j]*v[j];
        return a;
    }
    bool meet(int u,int a,int b) const{
        if(u%18)return false;
        int h=-sg*u/18;
        int w=(a%3==0)+(b%3==0);
        return w==0?(h-2)%3==0:w==1?(h-6)%9==0:h%9==0;
    }
    bool friends(const Column& a,const Column& b) const {
        int u=ip(a.q,b.q);
        if(tame&&!meet(u,a.degree,b.degree))return false;
        return (648/a.t-ip(a.q,a.q))*(648/b.t-ip(b.q,b.q))>=u*u;
    }

    void add(int cost,int t){
        assert(ip(q,q)*t==cost);
        if(t==2){
            bool odd=false;
            for(int i=0;i<n;i++)if(q[i]%2)odd=true;
            if(!odd)return;
        }
        row y={},ev={};
        for(int i=0;i<n;i++){
            y[i]=g[i]*q[i];ev[i]=y[i]*m[i]/2;
            assert(2*ev[i]==y[i]*m[i]);
        }
        for(int i=0;i<n;i++)assert(dot(A[i],y,n)==sg*9*y[i]);
        int d=0;
        for(int i=0;i<n;i++)d+=ev[i]*a[i]*g[i];
        if(!d||d%9)return;
        d/=9*sg;
        bool high=d%3==0;
        if(high!=(q[0]%3==0))return;
        if(high){if((d-3)%9||4000%(d/3)||abs(d)<6)return;}
        else if((d-1)%3||4000%d||abs(d)<4)return;
        if(tame&&!meet(ip(q,q),d,d))return;
        choices.push_back({q,ev,d,t});
    }
    void gen(int step,int cost,int t){
        if(step==nn){
            for(int k=nn;k<n;k++){
                int j=idx[k],v=0;
                for(int s=0;s<nn;s++)v-=q[idx[s]]*B[k-nn][idx[s]];
                v=red(v);if(v>50)v-=101;
                if(find(values[j].begin(),values[j].end(),v)==values[j].end())return;
                q[j]=v;cost+=t*m[j]*g[j]*g[j]*v*v;
                if(cost>648)return;
            }
            add(cost,t);return;
        }
        int j=idx[step];
        for(int x:values[j]){
            int z=cost+t*m[j]*g[j]*g[j]*x*x;
            if(z>648)continue;
            q[j]=x;
            gen(step+1,z,t);
        }
    }
    // Solve C(gq)=9s(gq) modulo 101, reconstruct within [-26,26],
    // and check over the integers.  Enumerate each free parameter.
    void build(int sign,int R,int size,const mat& M,const mat& M2,const row& mult,const row& deg) {
        sg=sign;n=size;r=R;A=M;m=mult;a=deg;
        for(int i=0;i<n;i++)g[i]=(i<r?1:3);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int z=4*(M2[i][j]+9*sg*M[i][j]);
            int u=m[j]*g[i]*g[j];
            assert(z%u==0);G[i][j]=z/u;
        }
        for(int high:{0,1})for(int t:{1,2}){
            bool ok=true;
            if(t==2&&all_of(m.begin(),m.begin()+n,[](int u){return u==1;}))continue;
            for(int j=0;j<n;j++){
                values[j].clear();
                for(int x=-26;x<=26;x++){
                    if(x*x*t>G[j][j]||((t%2||m[j]%2)&&x%2))continue;
                    if(high ? (j<r?(x-6)%9:x%3) : (x-2)%3)continue;
                    values[j].push_back(x);
                }
                if(values[j].empty())ok=false;
                order[j]=j;
                for(int i=0;i<n;i++) B[i][j]=red((M[i][j]-9*sg*(i==j))*g[j]);
            }
            if(!ok)continue;
            stable_sort(order.begin(),order.begin()+n,[&](int i,int j){return values[i].size()>values[j].size();});
            int k=0;nn=0;
            for(int s=0;s<n;s++){
                int j=order[s],i=k;
                while(i<n&&!B[i][j])i++;
                if(i==n){idx[nn++]=j;continue;}
                swap(B[k],B[i]);int inv=1;
                while(red(B[k][j]*inv)!=1)inv++;
                for(int l=0;l<n;l++)B[k][l]=red(B[k][l]*inv);
                for(int h=0;h<n;h++)if(h!=k){
                    int x=B[h][j];if(!x)continue;
                    for(int l=0;l<n;l++)B[h][l]=red(B[h][l]-x*B[k][l]);
                }
                piv[k++]=j;
            }
            assert(nn+k==n);
            copy_n(piv.begin(),k,idx.begin()+nn);
            gen(0,0,t);
        }
    }
};



// First factor test.  R is the lower triangle of the residual Gram
// matrix in q coordinates.  Reaching a limit discards the entire
// test for that sign, never the case under consideration.
struct Factor{
    Phase &P;
    int n,calls=0;bool big=false;
    const vector<Column>&v;
    mat R;
    vector<int> ix,path;
    vector<vector<int>> terms;
    Factor(Phase &P):P(P),n(P.n),v(P.choices),R(P.G){
        for(int i=0;i<(int)v.size();i++)ix.push_back(i);
        if(v.empty()){bool ok=true; for(int i=0;i<n;i++)if(R[i][i])ok=false; if(ok)terms.push_back({});return;}
        stable_sort(ix.begin(),ix.end(),[&](auto i,auto j){
            auto cost=[&](int u){int z=0;for(int x:v[u].q)z+=x*x;return v[u].t*z;};
            return cost(i)>cost(j);});
        rec(0);
    }
    void rec(int k){
       if(++calls>=100000||terms.size()>=500){big=true;return;}
       int u=0;
       while(u<n&&!R[u][u])u++;
       if(u==n){terms.push_back(path);return;}
       for(int j=k;j<(int)ix.size();j++){
          auto &e=v[ix[j]];
          bool ok=true;
          for(int t:path)if(!P.friends(e,v[t])){ok=false;break;}
          if(!ok)continue;
          for(int a=0;a<n&&ok;a++){
             auto r=R[a][a]-e.t*e.q[a]*e.q[a];
             if(r<0){ok=false;break;}
             for(int b=0;b<a;b++){
                int s=R[b][b]-e.t*e.q[b]*e.q[b], w=R[a][b]-e.t*e.q[a]*e.q[b];
                if(r*s<w*w){ok=false;break;}
             }
          }
          if(!ok)continue;
          path.push_back(ix[j]);
          for(int a=0;a<n;a++)for(int b=0;b<=a;b++)
              R[a][b]-=e.t*e.q[a]*e.q[b];
          rec(j);
          for(int a=0;a<n;a++)for(int b=0;b<=a;b++)
              R[a][b]+=e.t*e.q[a]*e.q[b];
          path.pop_back();if(big)return;
       }
    }
};


struct Case{
 Phase ph[2];
 int r,c,w,n;
 row inU={},m={},a={},D={},known={},selected={},res={};
 mat A={},A2={},cons[2]={};int p[2]; row constraints[2*N]; int nreq=0, test[N][2*N], ncheck[N];
 int ncon[2]={},needed=0;
 bool pass=false,built=false,possible=false;
 string line;

 // Eliminate unknown coordinates over F_5 for early rejection.
 void project(int t) {
    mat B=A;
    for(int i=0;i<n;i++)B[i][i]-=9*(1-2*t);
    int k=0;
    for(int j=0;j<n;j++)if(!known[j]){
       int i=k;
       while(i<n&&!mod(B[i][j]))i++;
       if(i==n)continue;
       swap(B[k],B[i]);
       int inv=1;
       while(mod(B[k][j]*inv)!=1)inv++;
       for(int u=k+1;u<n;u++){
          int v=mod(B[u][j]*inv);
          for(int l=0;l<n;l++)B[u][l]=mod(B[u][l]-v*B[k][l]);
       }
       k++;
    }
    ncon[t]=n-k;
    for(int i=k;i<n;i++){
       cons[t][i-k]=B[i];
       for(int j=0;j<n;j++)if(!known[j])assert(mod(B[i][j])==0);
    }
 }
 // The input is D-prime or R from the manuscript, on this block.
 bool check(const row& v, bool vacuum) {
    for(int t=0;t<2;t++){
       int same=-1;
       for(int i=0;i<n;i++){
          int b=dy(a[i]);
          int u=dot((t?A2:A)[i],v,n);
          if(u%b)return false;
          if(vacuum&&b==32&&u)return false;
          if(selected[i]){
             int h=abs(u/b)%2;
             if(same<0)same=h;
             if(h!=same)return false;
          }
       }
       if(!vacuum)p[t]=same;
       else if(p[t]!=same)return false;
    }
    return true;
 }

 vector<vector<int>> factors[2];
 bool skipped[2]={};
 bool usable(const Column& y){
     int u=dy(y.degree);
     if(dot(y.eval,D,n)%u)return false;
     int k=dot(y.eval,res,n);
     if(k%u||(u==32&&k))return false;
     return true;
 }
 bool compatible(int s, const vector<int>& path){
     int sg=1-2*s;
     vector<row> W;
     for(int i:path){
         auto&y=ph[s].choices[i];
         if(!usable(y))return false;
         if((!uniform_case&&dy(y.degree)<=4)||dy(y.degree)==32)W.push_back(y.eval);
     }
     if(!(needed&(1<<s)))return true;
     for(int i=0;i<n;i++){
         row b=A[i];b[i]-=9*sg;W.push_back(b);
     }
     for(int i=0;i<n;i++)if(selected[i]||known[i]){
         row h={};h[i]=1;h[n]=res[i];W.push_back(h);
     }
     int k=0,z=W.size();
     for(int j=0;j<n;j++){
         int i=k;
         while(i<z&&!mod(W[i][j]))i++;
         if(i==z)continue;
         swap(W[k],W[i]);
         int inv=1;
         while(mod(W[k][j]*inv)!=1)inv++;
         for(int u=k+1;u<z;u++){
             int v=mod(W[u][j]*inv);
             for(int l=j;l<=n;l++)W[u][l]=mod(W[u][l]-v*W[k][l]);
         }
         k++;
     }
     for(int i=k;i<z;i++)if(mod(W[i][n]))return false;
     return true;
 }
 bool viable(int s){
    if(skipped[s])return true;
    for(auto&v:factors[s])if(compatible(s,v))return true;
    return false;
 }
 bool makeF(int s) {
    ph[s].tame=w==0;
    ph[s].build(1-2*s,r,n,A,A2,m,a);
    if(ph[s].choices.size()>100){skipped[s]=true;return true;}
    Factor f(ph[s]);
    if(f.big){skipped[s]=true;return true;}
    factors[s]=move(f.terms);
    return !factors[s].empty();
 }

 void test0(int j,int cost,bool ok){
    if(cost>=576)return;
    if(j<n){
       if(!selected[j]){res[j]=0;test0(j+1,cost,ok);return;}
       int d=dy(a[j]);
       for(int v=d;v<=23;v+=2*d)for(int s:{1,-1}){
          res[j]=s*v;
          int b=cost+m[j]*v*v;
          if(b>=576)break;
          bool good=true;
          for(int l=0;l<ncheck[j];l++)
            if(mod(dot(constraints[test[j][l]],res,j+1))){good=false;break;}
          if(!good)continue;
          test0(j+1,b,ok||(j>=r&&a[j]==4&&v%5&&(!uniform_case||inU[j])));
          if(pass)return;
       }
       return;
    }
    if(!ok)return;
    if(!check(res,true))return;
    for(int t=0;t<2;t++)if(needed&(1<<t))
       for(int u=0;u<ncon[t];u++)if(mod(dot(cons[t][u],res,n)))return;
    counts[5]++;
    for(int j=0;j<n;j++)if(m[j]>2){assert(!w);return;}
    if(!built){possible=makeF(0)&&makeF(1);built=true;}
    if(!possible)return;
    if(!viable(0))return;
    counts[6]++;
    if(!viable(1))return;
    counts[7]++;pass=true;
 }
 // Choose marked orbits first, then the signed vacuum entries R.
 void masks(int j,int cost,bool mark){
    if(cost>=576)return;
    if(j<n){
       selected[j]=0;
       masks(j+1,cost,mark);
       if(pass)return;
       int d=dy(a[j]);
       if(d>=16||(d==8&&!(j>=r&&a[j]==-8)))return;
       if(a[j]%5&&!(j>=r&&(a[j]==4||a[j]==-8)))return;
       selected[j]=1;
       masks(j+1,cost+m[j]*d*d,mark||(j>=r&&a[j]==4&&(!uniform_case||inU[j])));
       return;
    }
    if(!mark)return;
    for(int i=0;i<n;i++)D[i]=selected[i]*(i<r?1:3)*a[i];
    if(!check(D,false))return;
    nreq=0;
    for(int i=0;i<n;i++)ncheck[i]=0;
    for(int t=0;t<2;t++)if(needed&(1<<t))
       for(int u=0;u<ncon[t];u++)constraints[nreq++]=cons[t][u];
    int k=0;
    for(int j=n-1;j>=0;j--)if(selected[j]){
       int i=k;
       while(i<nreq&&!mod(constraints[i][j]))i++;
       if(i==nreq)continue;
       swap(constraints[i],constraints[k]);
       int inv=1;
       while(mod(constraints[k][j]*inv)!=1)inv++;
       for(int u=k+1;u<nreq;u++){
          int v=mod(constraints[u][j]*inv);
          for(int l=0;l<n;l++)constraints[u][l]=mod(constraints[u][l]-v*constraints[k][l]);
       }
       test[j][ncheck[j]++]=k++;
    }
    if(k==accumulate(selected.begin(),selected.end(),0))return;
    counts[4]++;
    test0(0,0,false);
 }

 using Z=__int128;
 // Final test. Keep the positive semidefinite complement of the Gram
 // matrix of the chosen columns. D0 is the sequence of leading minors
 // for nonzero pivots. diag and cross are fraction-free Schur entries.
 struct Candidate{int id,energy,hcost;long long diag,cross[12];};
 long long D0[12],visited;
 vector<int> path;

 bool extend(const vector<Candidate>& choices,int cost,int hcost,int depth){
   if(!cost)return !hcost;
   if(choices.empty())return false;
   int count=0,maxcost=0,hi=0;
   for(auto&e:choices)if(e.hcost<=hcost&&e.energy<=cost){
      if(e.hcost)maxcost=max(maxcost,(e.energy+e.hcost-1)/e.hcost);
      else hi+=e.energy;
      count++;
   }
   if(!count||maxcost*hcost+hi<cost)return false;
   assert(depth<11);
   auto &P=ph[1];
   ++visited;
   for(int t=0;t<int(choices.size());t++){
       auto &a=choices[t];
       if(a.hcost>hcost||a.energy>cost) continue;
       auto &A=P.choices[a.id];
       path.push_back(a.id);
       if(cost==a.energy){
         if(hcost==a.hcost)return true;
         path.pop_back(); continue;
       }

       vector<Candidate> out;
       out.reserve(choices.size()-t);
       int next=depth+int(a.diag>0);
       if(a.diag>0)D0[depth+1]=a.diag;
       for(int k=t;k<int(choices.size());k++){
         Candidate b=choices[k];
         if(b.hcost+a.hcost>hcost||b.energy+a.energy>cost)continue;
         auto &B=P.choices[b.id];
         auto w=P.ip(A.q,B.q);
         if(!P.meet(w,A.degree,B.degree))continue;
         long long val=-w/18;
         for(int l=0;l<depth;l++)
            {Z v=Z(D0[l+1])*val-Z(a.cross[l])*b.cross[l];assert(v%D0[l]==0);val=v/D0[l];}
         Z num=Z(a.diag)*b.diag-Z(val)*val;
         if(num<0)continue;
         if(a.diag>0){assert(num%D0[depth]==0);b.diag=num/D0[depth];b.cross[depth]=val;}
         out.push_back(b);
       }
       if(extend(out,cost-a.energy,hcost-a.hcost,next))return true;
       path.pop_back();
   }
   return false;
 }


 bool solve(){
    int total=0;
    auto &P=ph[1];
    assert(P.tame);assert(!w&&c==1&&m[r]==1);
    for(int j=0;j<n;j++)total+=P.G[j][j]*m[j]*P.g[j]*P.g[j];
    assert(total%648==0&&P.G[r][r]==36);
    vector<Candidate> y;
    for(int i=0;i<(int)P.choices.size();i++){
        auto &u=P.choices[i];

        assert(P.meet(P.ip(u.q,u.q),u.degree,u.degree));
        int cost=P.ip(u.q,u.q)/18;
        int b=u.q[r]*u.q[r]*u.t/4;
        assert(b||cost*u.t==36);
        y.push_back({i,u.t*cost,b,36/u.t-cost,{}});
    }
    stable_sort(y.begin(),y.end(),[](const auto&a,const auto&b){return a.energy>b.energy;});
    D0[0]=1;visited=0;path.clear();
    bool ok=extend(y,total/18,9,0);
    cout<<counts[0]<<" "<<y.size()<<" "<<visited<<" "<<ok;

    cout<<"\n";
    return ok;
 }

 void run(const string &data){
    line=data;istringstream f(line);
    int sig;f>>r>>c>>w>>sig;n=r+c;assert(n<=N);
    assert(0<r&&0<c&&n<N&&n+w<=N);
    for(int j=0;j<n+w;j++){f>>m[j]>>a[j];assert(a[j]);}
    counts[0]++;
    assert(n<N&&n+w<=N);
    for(int j=n;j<n+w;j++)if(a[j]%5)return;
    counts[1]++;
    for(int i=0;i<r;i++)for(int j=0;j<r;j++)f>>A[i][j];
    for(int i=r;i<n+w;i++)for(int j=0;j<r;j++){
        int u;f>>u;
        if(i>=n)continue;
        assert(m[i]*u%2==0&&m[j]*u%2==0);
        A[i][j]=3*m[j]*u/2;
        A[j][i]=3*m[i]*u/2;
    }
    assert(f);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)
       A2[i][j]+=A[i][k]*A[k][j];
    for(int j=0;j<n;j++){
        D[j]=a[j]*(j<r?1:3);
        known[j]=(!uniform_case&&dy(a[j])<=4)||dy(a[j])==32;
    }
    for(int i=0;i<n;i++){
       auto z=dot(A[i],D,n);
       for(int s=0;s<2;s++)if(mod(z+(1-2*s)*9*D[i]))needed|=1<<s;
    }
    assert(needed);
    if(uniform_case){
        // C^2 D = 81D.  C D is proportional over F_5 to the
        // restriction of D to the principal five-block.
        int possible_scalars=30;
        bool critical_candidate=false;
        for(int i=0;i<n;i++){
            if(mod(dot(A2[i],D,n)-81*D[i]))return;
            int z=mod(dot(A[i],D,n));
            if(!z)continue;
            inU[i]=1;
            if(i>=r&&a[i]==4)critical_candidate=true;
            for(int t=1;t<5;t++)if(mod(z-t*D[i]))possible_scalars&=~(1<<t);
        }
        if(!possible_scalars)return;
        counts[14]++;
        if(!critical_candidate)return;
        counts[15]++;
    }
    for(int s=0;s<2;s++)if(needed&(1<<s))project(s);
    counts[needed==3?2:3]++;

    masks(0,0,false);
    if(built)counts[12]++;
    if(pass)assert(needed==2&&w==0&&c==1&&m[r]==1&&r>=7&&skipped[1]);
    if(pass)counts[8+int(skipped[0])+int(skipped[1])*2]++;
    if(pass){
        int j=0;
        while(j<n&&m[j]<=2)j++;
        assert(j==n);
        bool survives=solve();
        if(survives)counts[13]++;
    }
 }
};
int main(int argc,char**argv){
 assert(argc==1||(argc==2&&string(argv[1])=="--uniform"));
 uniform_case=argc==2;
 ios::sync_with_stdio(false);cin.tie(nullptr);string s;
 while(getline(cin,s)){Case z;z.run(s);}
 cout<<"Initial assignments "<<counts[0]<<"\n"
     <<"After the higher-phase test "<<counts[1]<<"\n"
     <<"Both signs "<<counts[2]<<", one sign "<<counts[3]<<"\n"
     <<"Neutral orbit sizes at most two, entering the active test "<<counts[12]<<"\n"
     <<"Deferred to the final Gram test "<<counts[10]<<"\n"
     <<"Remaining "<<counts[13]<<"\n";
 assert(counts[0]==228511&&counts[1]==156877);
 if(uniform_case){
     cout<<"Uniform projected degree test "<<counts[14]<<"\n"
         <<"Degree 36 in the principal five-block "<<counts[15]<<"\n";
     assert(counts[14]==35007&&counts[15]==15674);
     assert(counts[2]==10872&&counts[3]==4802&&counts[12]==742);
     assert(counts[10]==23&&counts[13]==0);
     return 0;
 }
 assert(counts[2]==152075);
 assert(counts[12]==1841&&counts[10]==21&&counts[13]==0);
}
