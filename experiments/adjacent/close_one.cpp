// Exact one-bit pairs at short gaps, with coprime coefficients through three.
#include "gap_segment.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <limits>
#include <utility>
using namespace std;

constexpr U scale=U{1}<<32;
struct Result {
    U best=numeric_limits<U>::max(), p=0, gap=0, a=0, b=0;
    U count=0, small=0;
    void add(U delta, U x, U g, U u, U v, U j) {
        // The error in the signed linear form is less than six units.
        if (delta+6<scale) ++count;
        if (delta+6<scale && j*(delta+6)<scale) ++small;
        if (delta<best) { best=delta; p=x; gap=g; a=u; b=v; }
    }
};
void run(U j) {
    const U x=U{1}<<j, first=(12*x+4)/5, last=27*x/10, n=last-first+1;
    auto values=segment(first,n+96);
    vector<bool> even(n);
    vector<U> primes;
    U acc=0;
    for (U i=values.size();i-->0;) {
        U phi=values[i];
        if (i<n) {
            even[i]=phi%4==0;
            if ((first+i)%4==3 && phi==first+i-1) primes.push_back(i);
        }
        values[i]=acc;
        acc=(acc+scale*(phi/2))>>1;
    }
    Result ans[2][3];
    for (U i:primes) {
        U p=first+i, u=values[i];
        for (U g=1;g<=min(i,j*j);++g) {
            if (!even[i-g]) continue;
            U v=values[i-g];
            for (auto [a,b]:{pair<U,U>{1,1},{1,2},{1,3},{3,1},{3,2}}) {
                U d=max(a*u,b*v)-min(a*u,b*v);
                for (U t=max(a,b)-1;t<3;++t) {
                    ans[1][t].add(d,p,g,a,b,j);
                    if (g<=j) ans[0][t].add(d,p,g,a,b,j);
                }
            }
        }
    }
    for (int w=0;w<2;++w) for (int t=0;t<3;++t) {
        auto r=ans[w][t];
        assert(r.p && r.gap);
        U k=x;
        for (;k<=21*x/20;++k) {
            U y=r.p-k;
            if (y%4==3 && phi_trial(y)==y-1 && phi_trial(y-r.gap)%4==0) break;
        }
        assert(k<=21*x/20);
        cout<<j<<'\t'<<(w?j*j:j)<<'\t'<<t+1<<'\t'<<r.count<<'\t'<<r.small
            <<'\t'<<r.best<<'\t'<<r.p<<'\t'<<r.gap<<'\t'<<r.a<<'\t'<<r.b<<'\t'<<k<<endl;
    }
}
int main() {
    cout<<"j\tmax_gap\theight\tunder_one\tunder_1_j\tdelta32\tp\tgap\tA\tB\tK\n";
    for (U j=11;j<=25;++j) run(j);
}
