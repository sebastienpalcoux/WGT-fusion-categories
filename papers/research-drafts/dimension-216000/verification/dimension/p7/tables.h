// A connected summand of Q containing a single top coordinate.
struct Single {
    static constexpr int limit=22050;
    int M=1,n=0;
    int q[5][5]{},b[5][5]{},powers[5]{};
    int y[5]{};
    int sign=0;
    vector<int> choose[5];
    vector<vector<int>> lookup;
    using Extra=array<int,4>;
    using Bank=map<int,vector<Extra>>;
    map<int,Bank> data;
    vector<unsigned char> useful;
    void save(int t){
        int val=0;
        for(int i=0;i<n;i++)val+=q[0][i]*y[i];
        Extra c{};
        for(int i=1;i<n;i++)c[i-1]=y[i];
        data[t][val].push_back(c);
    }
    int offset(int x){return (x%M+M)%M;}
    bool check(int tau){
        y[0]=tau;
        for(int i=0;i<n;i++){
            int h=0,l=0;
            for(int j=0;j<n;j++){
                h+=q[i][j]*y[j];l+=b[i][j]*y[j];
            }
            if(l||(h-4*y[i])%M)return false;
            if(i==0){
                if(!b[i][i]&&(h-16)%32)return false;
            }else if(h%((y[i]/powers[i])*(b[i][i]?1:32)))return false;
        }
        return true;
    }
    void finish(){
        if(b[0][0]){
            int h=0;for(int i=1;i<n;i++)h-=b[0][i]*y[i];
            if(h%b[0][0])return;
            int t=h/b[0][0];
            if(abs(t)>limit||!useful[t+limit])return;
            if(check(t))save(t);
            return;
        }
        if(n==1)return;
        int v=0;
        for(int i=1;i<n;i++){
            int h=0,l=0;
            for(int j=1;j<n;j++){
                h+=q[i][j]*y[j];l+=b[i][j]*y[j];
            }
            if(l)return;
            if(i==1)v=offset((4*y[i]-h)*sign);
            else if((h+q[i][0]*v-4*y[i])%M)return;
        }
        for(int t:lookup[v])if(check(t))save(t);
    }
    void rec(int i){
        if(i==n){finish();return;}
        if(i>4)abort();
        for(int h:choose[i]){y[i]=h;rec(i+1);}
    }
    Single(const vector<int>&key,const vector<int>&T,const vector<int>&odd){
        n=key[0];M=key[1];assert(n<=5);
        useful.resize(2*limit+1);for(int t:T)useful[t+limit]=1;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)q[i][j]=key[2+i*n+j];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            b[i][j]=(i==j?16:0);
            for(int k=0;k<n;k++)b[i][j]-=q[i][k]*q[k][j];
        }
        for(int i=1;i<n;i++){
            powers[i]=abs(q[i][0]);assert(powers[i]==2||powers[i]==4);
            for(int u:odd)if(powers[i]==4||((u%3==0)+(u%5==0)+(u%7==0)>=2)){
                for(int s:{1,-1})choose[i].push_back(s*u*powers[i]);
            }
        }
        if(n==1){
            for(int t:T)if(check(t))save(t);
            return;
        }
        lookup.resize(M);
        for(int t:T)if((t-q[0][0])%4==0)lookup[offset(t)].push_back(t);
        for(int j=1;j<M;j++)if(offset(q[1][0]*j)==1){sign=j;break;}
        assert(sign);
        rec(1);lookup.clear();useful.clear();
    }
    const Bank *reach(int t)const{
        auto h=data.find(t);
        return h==data.end()?nullptr:&h->second;
    }
};
