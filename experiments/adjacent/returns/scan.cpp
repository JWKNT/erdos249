// Exact two-term returns with a nonzero middle increment.
#include <algorithm>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;

using U = unsigned __int128;
constexpr int stop=1<<22, last=stop+116, bits=48, cap=52, len=16;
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
int weight(int n){return phi[n]+phi[n+1]/2;}
struct Winner{
    int n=0,v=0,k=0,gap=0;
    U low=inf,high=inf,other=inf;
    void test(int a,int b,int g,Interval err){
        if(err.lo>=high){other=min(other,err.lo);return;}
        int depth=a/3+6;
        for(;2*depth+6<=b;depth++)
            if(phi[a-1-depth]%4==2 && phi[b-1-depth]%4==0)break;
        if(2*depth+6>b)return;
        if(err.hi<high){
            other=min(other,low);
            n=a;v=b;k=depth;gap=g;
            low=err.lo;high=err.hi;
        }else other=min(other,err.lo);
    }
    void write()const{
        if(!n){cout<<"\t-\t-\t-\t-\t-\t-\t-\t-\t-";return;}
        cout<<'\t'<<n<<'\t'<<v<<'\t'<<k<<'\t'<<gap<<'\t'<<level(n-1,v-1)
            <<'\t'<<level(n,v)<<'\t';
        out(low);cout<<'\t';out(high);cout<<'\t';
        if(other==inf)cout<<'-';else out(other);
    }
};
void scan(int j){
    vector<int> starts(1<<j);
    iota(starts.begin(),starts.end(),1<<j);
    sort(starts.begin(),starts.end(),[](int a,int b){
        return make_pair(weight(a),a)<make_pair(weight(b),b);
    });
    int64_t constant=0,total=0,drop=0,prior=0,adjacent=0,small=0,tiny=0;
    Winner best[4];
    for(size_t i=0;i<starts.size();i++){
        int v=starts[i];
        for(size_t k=i+1;k<starts.size();k++){
            int n=starts[k];
            if(weight(n)!=weight(v) || 5*n>7*v)break;
            if(phi[n]==phi[v]){constant++;continue;}
            total++;
            int m=level(n-1,v-1),mid=level(n,v);
            if(level(n+1,v+1)!=m+2)abort();
            Interval e=score(n-1,v-1,m);
            if(mid>=m){best[0].test(n,v,0,e);continue;}
            drop++;
            if(e.hi<(U(1)<<96))small++;
            if(e.hi<(U(1)<<90))tiny++;
            best[1].test(n,v,0,e);
            Interval t=score(n,v,mid);
            best[2].test(n,v,0,{max(e.lo,t.lo),max(e.hi,t.hi)});
            for(int g=1;g<=8;g++)if(phi[n-g]==phi[v-g]){
                prior++;adjacent+=(g==1);
                best[3].test(n,v,g,e);
                break;
            }
        }
    }
    for(int i=0;i<4;i++){
        cout<<j<<'\t'<<i<<'\t'<<constant<<'\t'<<total<<'\t'<<drop<<'\t'
            <<prior<<'\t'<<adjacent<<'\t'<<small<<'\t'<<tiny;
        best[i].write();cout<<'\n';
    }
    cout.flush();
}
int main(){
    init();
    cout<<"j\tmode\tconstant\treturns\tdrops\tprior\tadjacent\tunder16\tunder1024"
          "\tn\tv\tK\tg\tM_before\tM_middle\tlo100\thi100\tother100\n";
    for(int j=9;j<=21;j++)scan(j);
}
