// Linear pruning modulo 64. Eliminate the complementary coordinates first,
// then the unassigned degrees in reverse order, storing one test per pivot.
struct Dyadic {
    static constexpr int M=64,L=2*N+2;
    using Eq=array<int,L>;
    vector<Eq> rows;
    vector<Eq> head;
    Eq pivot[N]{};
    int n=0,a=0,base[N]{};
    int rem(int x){return (x%M+M)%M;}
    void eliminate(int col,int init,int step,int record){
        int best=M,key=-1;
        for(int j=0;j<(int)rows.size();j++){
            int x=rows[j][col],b=x&-x;
            if(b&&b<best){best=b;key=j;}
        }
        int scale=best*step;
        if(scale>=M){
            for(auto&e:rows)if(e[col]){
                e[L-1]=rem(e[L-1]+e[col]*init);e[col]=0;
            }
            return;
        }
        // Normalize the least dyadic valuation, then eliminate the column.
        auto &r=rows[key];
        int mul=1;while(rem(mul*r[col])!=best)mul+=2;
        for(int &v:r)v=rem(mul*v);
        for(int i=0;i<(int)rows.size();i++)if(i!=key&&rows[i][col]){
            auto&e=rows[i];assert(!(e[col]%best));
            int z=e[col]/best;
            for(int j=0;j<L;j++)e[j]=rem(e[j]-z*r[j]);
        }
        if(record>=0)pivot[record]=r;
        // Existence of an integer of the required parity in the pivot row.
        r[L-1]=rem(r[L-1]+init*best);r[col]=0;
        for(int &v:r)v=rem(v*(M/scale));
    }
    void build(int n_,int a_,int mode,const Mat&Q,const Mat&B,
               int count,const int *order,const int *power,const bool *covered){
        n=n_;a=a_;rows.clear();head.clear();
        for(int i=0;i<n;i++){
            pivot[i].fill(0);
            if(mode)continue;
            Eq e{},f{};
            for(int j=0;j<n;j++){e[j]=rem(Q[i][j]);f[n+j]=rem(B[i][j]);}
            e[n+i]=M-1;
            rows.push_back(e);rows.push_back(f);
        }
        if(mode)return;
        Eq sum{};sum[L-2]=M/4;
        for(int j=0;j<a;j++)sum[j]=M/4;
        rows.push_back(sum);
        for(int j=0;j<n;j++)eliminate(j,j<a?1:0,2,-1);
        for(int j=a;j<n;j++)if(covered[j])eliminate(n+j,power[j],2*power[j],-1);
        for(int j=count-1;j>=0;j--){
            int i=order[j];
            eliminate(n+i,power[i],2*power[i],i);
        }
        for(const auto&e:rows){
            if(any_of(e.begin(),e.end(),[](int x){return x!=0;}))head.push_back(e);
        }
    }
    bool ready(const Top&t,int h){
        auto eval=[&](const Eq&e){
            int v=e[L-1]+h*e[L-2];
            for(int i=0;i<a;i++)v+=e[n+i]*t[i];
            return rem(v);
        };
        for(const auto&e:head)if(eval(e))return false;
        for(int i=a;i<n;i++)base[i]=eval(pivot[i]);
        return true;
    }
    int value(int i,int depth,const int *order,const Row&y)const{
        int v=base[i];const Eq&e=pivot[i];
        for(int j=0;j<depth;j++)v+=e[n+order[j]]*y[order[j]];
        return v;
    }
    bool allowed(int i,int v,int y)const{return (v+pivot[i][n+i]*y)%M==0;}
};
