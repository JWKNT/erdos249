// Search for two equal-totient pairs with almost the same real difference.
// Compile with clang++ -std=c++20 -O3 one_step_scan.cpp -o /tmp/one_step_scan
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;
using Wide = __int128;
constexpr int limit = (3 << 24)+100;
vector<unsigned> phi(limit);
constexpr int terms = 48;

struct Point {
    Wide tail;
    int n, value, old, pre;
};
struct Edge {
    int64_t bin;
    int gap, older, m, b, n, v;
    auto key() const { return tie(bin,gap,older,m,b); }
    bool operator<(const Edge& e) const {
        if (key() != e.key()) return key() < e.key();
        return tie(n,v) < tie(e.n,e.v);
    }
};

int depth(int X,int n,int v,int y,int z,bool both) {
    for (int K = X+n%4; K <= min(X+10000, X+3*X/100); K+=4) {
        if (phi[n-1-K] != unsigned(n-2-K) || phi[v-1-K]%4 || phi[z-1-K]%4) continue;
        if (both ? phi[y-1-K] == unsigned(y-2-K) : phi[y-1-K]%4 == 0) return K;
    }
    return 0;
}

void scan(int j) {
    int X = 1<<j, lo = (24*X+9)/10, hi=27*X/10;
    vector<Point> points;
    int pre=0, old=0;
    for (int n=lo-16; n<=hi; n++) {
        if (n>=lo && phi[n-1]==unsigned(n-2)) {
            Wide tail=0;
            for(int i=1;i<=terms;i++) tail=2*tail+phi[n+1+i]/2;
            points.push_back({tail,n,int(phi[n]),old,pre});
        }
        old=pre;
        pre=(2*pre+phi[n]/2)%65536;
    }
    sort(points.begin(),points.end(),[](const Point& a,const Point& b){
        return tie(a.value,a.n)<tie(b.value,b.n);
    });
    for(int J=3;J<=8;J++){
        int A=1<<J;
        vector<Edge> edges;
        for(size_t i=0;i<points.size();i++){
            const auto& a=points[i];
            for(size_t k=i+1;k<points.size() && points[k].value==a.value;k++){
                const auto& b=points[k];
                int m=countr_zero(unsigned(b.n-a.n));
                if(m>J || a.old%(1<<m) || b.old%(1<<m))continue;
                int64_t bin=int64_t((a.tail-b.tail)>>(terms-4));
                edges.push_back({bin,(b.n-a.n)%(2*A),(b.old-a.old)&(A/2-1),
                                 m,a.pre%(1<<m),a.n,b.n});
            }
        }
        sort(edges.begin(),edges.end());
        for(size_t i=0;i<edges.size();i++){
            const auto& a=edges[i];
            for(size_t k=i+1;k<edges.size() && edges[k].key()==a.key();k++){
                int n=a.n,v=a.v,y=edges[k].n,z=edges[k].v;
                if (n==y||v==z||n==z||v==y) continue;
                int K=depth(X,n,v,y,z,true),K1=depth(X,n,v,y,z,false);
                if(!K||!K1) continue;
                cout<<j<<'\t'<<J<<'\t'<<a.m<<'\t'<<n<<'\t'<<v<<'\t'<<y<<'\t'<<z
                    <<'\t'<<K<<'\t'<<K1<<'\n';
            }
        }
        cerr<<j<<' '<<J<<' '<<points.size()<<' '<<edges.size()<<'\n';
        cout.flush();
    }
}
int main(){
    iota(phi.begin(),phi.end(),0u);
    for(int p=2;p<limit;p++)if(phi[p]==unsigned(p))
        for(int n=p;n<limit;n+=p)phi[n]-=phi[n]/p;
    cout<<"j\tJ\tm\tn\tv\ty\tz\tK\tK1\n";
    for(int j=18;j<=24;j++)scan(j);
}
