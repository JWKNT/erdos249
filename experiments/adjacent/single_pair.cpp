// Search one odd pair at a time. H and scores use exact fixed-point arithmetic.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;
using Wide = __int128;
constexpr int last = 26;
constexpr int limit = (1 << last)+100;
vector<unsigned> phi(limit);

struct Point {
    Wide tail;
    uint64_t prefix;
    int n, value, older;
};

struct Best {
    Wide score = Wide(1)<<120;
    int n=0,v=0,m=0,t=0,K=0;
    int64_t total=0, half=0, small=0;
    void include(const Point& a, const Point& b, int level, int split) {
        Wide raw = b.tail-a.tail;
        if(raw<0)raw=-raw;
        // Real absolute difference times 2^49, plus a certified remainder.
        Wide upper=2*raw+b.n+51;
        Wide scaled=upper<<(40-split);
        total++;
        half += scaled < (Wide(1)<<88);
        small += scaled < (Wide(1)<<85);
        if(scaled>=score)return;
        for(int k=(b.n+1)/3;2*k+6<=a.n;k++){
            if(phi[a.n-1-k]%4==2 && phi[b.n-1-k]%4==0) {
                score=scaled; n=a.n; v=b.n; m=level; t=split; K=k;
                break;
            }
        }
    }
};

void scan(int j){
    vector<Point> points;
    uint64_t pre=0,old=0;
    int lo=1<<(j-1), hi=1<<j;
    for(int n=lo-64;n<hi;n++){
        if(n>=lo && phi[n-1]==unsigned(n-2)){
            Wide tail=0;
            for(int i=1;i<=48;i++)tail=2*tail+phi[n+1+i]/2;
            points.push_back({tail,4*pre+phi[n]+phi[n+1]/2,n,int(phi[n]),int(old&65535)});
        }
        old=pre;
        pre=2*pre+phi[n]/2;
    }
    sort(points.begin(),points.end(),[](const Point& a,const Point& b){
        return tie(a.value,a.n)<tie(b.value,b.n);
    });
    array<Best,3> best;
    for(size_t i=0;i<points.size();i++){
        const auto& a=points[i];
        for(size_t k=i+1;k<points.size() && points[k].value==a.value;k++){
            const auto& b=points[k];
            if(5*b.n>7*a.n)break;
            int m=countr_zero(unsigned(b.n-a.n));
            if(m>16 || a.older%(1<<m) || b.older%(1<<m))continue;
            int t=1+countr_zero(b.prefix-a.prefix);
            if(t>40)continue;
            best[t<m+2 ? 0 : t==m+2 ? 1 : 2].include(a,b,m,t);
        }
    }
    for(int i=0;i<3;i++){
        const auto& s=best[i];
        cout<<j<<'\t'<<i<<'\t'<<s.total<<'\t'<<s.half<<'\t'<<s.small<<'\t'
            <<s.n<<'\t'<<s.v<<'\t'<<s.m<<'\t'<<s.t<<'\t'<<s.K<<'\n';
    }
    cout.flush();
}

int main(){
    iota(phi.begin(),phi.end(),0u);
    for(int p=2;p<limit;p++)if(phi[p]==unsigned(p))
        for(int n=p;n<limit;n+=p)phi[n]-=phi[n]/p;
    cout<<"j\tkind\tcount\tbelow_half\tbelow_sixteenth\tn\tv\tm\tt\tK\n";
    for(int j=12;j<=last;j++)scan(j);
}
