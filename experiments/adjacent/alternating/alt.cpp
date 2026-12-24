// Two drops each followed by an extra jump, with equal incoming totients.
#include <algorithm>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;

using U = unsigned __int128;
constexpr int stop=1<<20, last=stop+116, bits=48, cap=52, len=16;
constexpr U inf=~U(0);
vector<int> phi(last+1);
vector<uint64_t> pre(stop+len);
vector<U> tail(last+1);
void init() {
    iota(phi.begin(),phi.end(),0);
    for(int p=2;p<=last;++p)if(phi[p]==p)
        for(int i=p;i<=last;i+=p)phi[i]-=phi[i]/p;
    for(int i=3;i<stop+len;++i)pre[i]=2*pre[i-1]+phi[i]/2;
    for(int i=last-1;i>=2;--i)tail[i]=(tail[i+1]+(U(phi[i+1]/2)<<bits))>>1;
}
int level(int n,int v) {
    uint64_t diff=pre[n]-pre[v];
    if(!(diff&((uint64_t(1)<<cap)-1))) {
        cerr<<"Increase level cap for "<<n<<","<<v<<'\n';exit(1);
    }
    return 1+__builtin_ctzll(diff);
}
struct Interval {
    U lo,hi;
};
Interval score(int n,int v,int m) {
    U d=max(tail[n],tail[v])-min(tail[n],tail[v]);
    return {(d>2 ? d-2 : 0)<<(cap-m), (d+2)<<(cap-m)};
}
void out(U x) {
    if(x>=10)out(x/10);
    cout<<char('0'+x%10);
}
struct Choice {
    int n=0,v=0,d=0,t=0,e=0,w=0;
    U upper=inf,lower=inf;
    int64_t options=0;
    void add(int nn,int vv,int dd,int tt,int ee,int ww,int count,
             Interval first,Interval second) {
        options+=count;
        lower=min(lower,max(first.lo,second.lo));
        U val=max(first.hi,second.hi);
        if(val<upper){
            n=nn;v=vv;d=dd;t=tt;e=ee;w=ww;upper=val;
        }
    }
};
struct Result {
    int64_t count=0,options=0;
    int K=0;
    Choice best;
    U other=inf;
    void add(const Choice& r) {
        if(!r.options)return;
        count++;options+=r.options;
        if(r.lower>=best.upper){other=min(other,r.lower);return;}
        int k=r.n/3+1;
        for(;2*k+21<=r.v;k++)
            if(phi[r.n-1-k]%4==2 && phi[r.v-1-k]%4==0)break;
        if(2*k+21>r.v)return;
        if(r.upper<best.upper){
            other=min(other,best.lower);
            best=r; K=k;
        }else other=min(other,r.lower);
    }
    void row(int j,int mode,int64_t all,int maxM)const {
        auto r=best;
        cout<<j<<'\t'<<mode<<'\t'<<all<<'\t'<<maxM<<'\t'<<count<<'\t'<<options;
        if(!K){
            for(int i=0;i<14;i++)cout<<"\t-";
            cout<<'\n';return;
        }
        cout<<'\t'<<r.n<<'\t'<<r.v<<'\t'<<K<<'\t'<<r.d<<'\t'<<r.t<<'\t'<<r.e<<'\t'<<r.w;
        for(int x:{r.d,r.t,r.e,r.w})cout<<'\t'<<level(r.n+x,r.v+x);
        cout<<'\t';out(r.lower);cout<<'\t';out(r.upper);cout<<'\t';
        if(other==inf)cout<<'-';else out(other);
        cout<<'\n';
    }
};
void scan(int j){
    vector<int> ns(1<<j);
    iota(ns.begin(),ns.end(),1<<j);
    sort(ns.begin(),ns.end(),[](int n,int v){return tie(phi[n],n)<tie(phi[v],v);});
    Result res[3];
    int64_t all=0;
    int maxM=0;
    for(size_t i=0;i<ns.size();++i){
        int v=ns[i];
        for(size_t k=i+1;k<ns.size();++k){
            int n=ns[k];
            if(phi[n]!=phi[v]||5*n>7*v)break;
            all++;
            Choice choices[3];
            int prev=level(n,v),drops=0,d=0,num=0;
            maxM=max(maxM,prev);
            struct Jump {int d,t,drops;int64_t start;Interval value;};
            Jump jumps[len];
            bool positive=true;
            int64_t start=0;
            for(int w=1;w<=len;++w) {
                int m=level(n+w,v+w);
                start=2*start+phi[n+w]/2-phi[v+w]/2;
                maxM=max(maxM,m);
                positive=positive&&(phi[n+w]>phi[v+w]);
                if(m<prev){drops++;d=w;}
                if(drops && m>prev+1) {
                    Interval cur=score(n+w,v+w,m);
                    for(int h=0;h<num;++h){
                        auto &p=jumps[h];
                        if(p.drops==drops)break;
                        int ways=p.drops*(drops-p.drops);
                        // The difference is the exact weighted sum on (p.t,w].
                        bool distinct=start!=p.start*(int64_t(1)<<(w-p.t));
                        for(int z=0;z<=int(distinct)+int(positive);z++)
                            choices[z].add(n,v,p.d,p.t,d,w,ways,p.value,cur);
                    }
                    jumps[num++]={d,w,drops,start,cur};
                }
                prev=m;
            }
            for(int z=0;z<3;z++)res[z].add(choices[z]);
        }
    }
    for(int z=0;z<3;z++)res[z].row(j,z,all,maxM);
    cout.flush();
}
int main(){
    init();
    cout<<"j\tmode\tall_pairs\tmax_M\tpairs\tquadruples\tn\tv\tK\td1\tt1\td2\tt2\tM_d1\tM_t1\tM_d2\tM_t2\tlo_100\thi_100\tother_lo_100\n";
    for(int j=9;j<=19;j++)scan(j);
}
