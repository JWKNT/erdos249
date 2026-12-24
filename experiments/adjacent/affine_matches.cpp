// clang++ -O3 -std=c++17 affine_matches.cpp -o /tmp/affine_matches
// /tmp/affine_matches > affine_matches.tsv 2> affine_witnesses.tsv
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <map>
#include <set>
#include <tuple>
#include <vector>
using namespace std;

using Wide = __int128_t;
constexpr int bits = 80;
struct Point { Wide tail; int i, label; };
struct Edge { int e, f, m; Wide bound; };
struct Report {
    int k=0, count=0, levels=0;
    vector<Edge> matching;
};
vector<int> phi;
bool prime(int x) {return phi[x]==x-1;}
int a(int x) {return phi[x]/2;}

Point point(int i, int d) {
    Wide tail=0;
    int label=0, mask=(1<<d)-1;
    for (int r=1;r<=bits;++r) tail+=(Wide(a(i+r))<<(bits-r));
    for (int r=d-1;r>=0;--r) label=(2*label+a(i-r))&mask;
    return {tail,i,label};
}
bool mark(int i,int k) {return (i-k)%4==3 && prime(i-k);}
void run(int d) {
    int x=1<<d, lo=(12*x+4)/5, hi=27*x/10;
    int cap=int(sqrt(x));
    vector<int> centers;
    for (int p=lo+1;p<hi;++p)
        if (prime(p) && prime((p+1)/2)) {
            assert(2*a(p+1)==a(p));
            centers.push_back(p);
        }
    map<pair<int,int>, vector<int>> hits;
    for(int offset=-1;offset<=1;++offset) {
        vector<Point> points;
        for(int p:centers) points.push_back(point(p+offset,d));
        sort(points.begin(),points.end(),[](Point u,Point v){return u.tail<v.tail;});
        vector<Edge> edges;
        // bound is an upper bound on 2^(bits+d) |s_i-s_j| / 2^m.
        for(size_t i=0;i<points.size();++i) {
            auto u=points[i];
            for(size_t j=i+1;j<points.size();++j) {
                auto v=points[j];
                Wide gap=v.tail-u.tail;
                if (gap>(Wide(cap)<<bits)) break;
                if (u.label==v.label) continue;
                int m=1+__builtin_ctz(unsigned(u.label^v.label));
                Wide upper=gap+hi+bits+2;
                if (upper<=(Wide(cap)<<bits) && upper<=(Wide(1)<<(bits+m-4)))
                    edges.push_back({u.i,v.i,m,upper<<(d-m)});
            }
        }
        sort(edges.begin(),edges.end(),[](Edge u,Edge v){
            return tie(u.bound,u.e,u.f)<tie(v.bound,v.e,v.f);
        });
        for(auto z:edges) {
            int left=min(z.e,z.f)-offset, right=max(z.e,z.f)-offset;
            int gap=right-left, odd=gap>>__builtin_ctz(unsigned(gap));
            auto &seen=hits[{left,right}];
            int level=z.m-1-(offset+1);
            for(int previous:seen) {
                int delta=abs(previous-level);
                assert(8LL*odd<=(1LL<<delta)+1);
            }
            seen.push_back(level);
            assert(seen.size()<=2);
        }
        Report best;
        int depths=0;
        for(int k=x;k<x+128;++k) {
            set<int> used, levels;
            vector<Edge> matching;
            for(auto z:edges) {
                if (used.count(z.e) || used.count(z.f)) continue;
                if (!mark(z.e,k)) swap(z.e,z.f);
                if (!mark(z.e,k) || (a(z.f-k)&1)) continue;
                assert((a(z.e-k)&1) && k+3<=min(z.e,z.f)-k && max(z.e,z.f)-k<=2*k+2);
                matching.push_back(z);
                used.insert(z.e);
                used.insert(z.f);
                levels.insert(z.m);
            }
            if(matching.empty()) continue;
            ++depths;
            int n=int(matching.size()), l=int(levels.size());
            if(tie(n,l)>tie(best.count,best.levels))
                best={k,n,l,matching};
        }
        for(auto z:best.matching)
            cerr<<d<<'\t'<<offset<<'\t'<<best.k<<'\t'<<z.e<<'\t'<<z.f<<'\t'<<z.m<<'\n';
        int repeated=0;
        for(auto &entry:hits) repeated+=entry.second.size()>1;
        cout<<d<<'\t'<<offset<<'\t'<<points.size()<<'\t'<<edges.size()<<'\t'
            <<depths<<'\t'<<best.k<<'\t'<<best.count<<'\t'<<best.levels;
        if(!best.count) cout<<"\t0\t0\t0\t0";
        else {
            Edge z=best.matching.front();
            Wide unit=Wide(1)<<(bits+d);
            // Divide in two 10^6 stages to stay within signed 128 bits.
            Wide scaled=z.bound*1000000;
            Wide score=(scaled/unit)*1000000+((scaled%unit)*1000000+unit-1)/unit;
            cout<<'\t'<<z.e<<'\t'<<z.f<<'\t'<<z.m<<'\t'<<int64_t(score);
        }
        cout<<'\t'<<repeated<<'\n';
    }
}

int main() {
    constexpr int top=24, limit=(27*(1<<top))/10+bits+2;
    phi.resize(limit+1);
    iota(phi.begin(),phi.end(),0);
    for(int p=2;p<=limit;++p) if(phi[p]==p)
        for(int j=p;j<=limit;j+=p) phi[j]-=phi[j]/p;
    cerr<<"d\toffset\tK\te\tf\tm\n";
    cout<<"d\toffset\tcenters\tedges\tdepths\tK\tmatched\tlevels\te\tf\tm\tupper_1e12\trepeated_so_far\n";
    for(int d=14;d<=top;++d) run(d);
}
