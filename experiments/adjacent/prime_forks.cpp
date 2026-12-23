// c++ -std=c++17 -O3 prime_forks.cpp -o /tmp/prime_forks
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using U = uint32_t;
using Count = uint64_t;
using Row = pair<U, U>;

int main(int argc, char** argv) {
    int last = argc > 1 ? stoi(argv[1]) : 25;
    assert(10 <= last && last <= 27);
    U bound = U(27ULL * (1u << last) / 10);
    vector<U> phi(bound+1);
    for (U i=1; i<=bound; ++i) phi[i]=i;
    for (U p=2; p<=bound; ++p) if (phi[p]==p)
        for (U i=p; i<=bound; i+=p) phi[i]-=phi[i]/p;
    cout << "X\tr\tprimes\tlow_pairs\tforward_pairs\tmatching\tgap\tp3\tp1\tK\tF\n";
    for (int j=10; j<=last; ++j) {
        U X=1u<<j, lo=(24ULL*X+9)/10, hi=27ULL*X/10;
        U r=ceil(log2(X*log(log(double(X))))), mask=(1u<<(r+1))-1;
        U f=0;
        vector<Row> rows;
        for (U i=lo-r; i<=hi; ++i) {
            f=(2*f+phi[i]/2)&mask;
            if (i<lo) continue;
            U p=i-r;
            // Remove the start term to get exactly r terms in the record.
            U word=(f-(phi[p]/2 << r))&mask;
            if (phi[p]==p-1) rows.emplace_back(word,p);
        }
        sort(rows.begin(),rows.end());
        Count forward=0, matching=0, low=0;
        tuple<U,U,U,U> best{X,0,0,0};
        for (size_t a=0, b; a<rows.size(); a=b) {
            b=a;
            Count n[2]={};
            U prev[2]={};
            while (b<rows.size() && rows[b].first==rows[a].first) {
                U p=rows[b].second, s=(p%4==3);
                ++n[s]; prev[s]=p;
                if (prev[1-s])
                    best=min(best,make_tuple(p-prev[1-s],prev[1],prev[0],rows[a].first));
                ++b;
            }
            forward+=n[0]*n[1];
            matching+=min(n[0],n[1]);
        }
        for (auto &row:rows) row.first &= mask>>1;
        sort(rows.begin(),rows.end());
        for (size_t a=0,b; a<rows.size(); a=b) {
            b=a;
            Count n[2]={};
            while (b<rows.size() && rows[b].first==rows[a].first)
                ++n[rows[b++].second%4==3];
            low+=n[0]*n[1];
        }
        U gap,p,q,w;
        tie(gap,p,q,w)=best;
        U K=0;
        if (p) {
            auto check=[&](U v) {
                U y=0;
                for (U t=1;t<=r;++t) y=(2*y+phi[v+t]/2)&mask;
                assert(y==w);
                return (y+((phi[v]/2)<<r))&mask;
            };
            assert(((check(p)-check(q))&mask)==(1u<<r));
            for (U k=X;k<=21ULL*X/20;++k) {
                U v=p+r-k;
                if (v%4==3 && phi[v]==v-1 && phi[q+r-k]%4==0) {
                    assert((q+r-k)%4==1 && phi[q+r-k]%4==0);
                    K=k; break;
                }
            }
        } else gap=0;
        cout<<X<<'\t'<<r<<'\t'<<rows.size()<<'\t'<<low<<'\t'<<forward<<'\t'
            <<matching<<'\t'<<gap<<'\t'<<p<<'\t'<<q<<'\t'<<K<<'\t'<<w<<'\n';
    }
}
