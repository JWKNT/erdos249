// Minimize |s_e-s_(e-g)| / 2^m at the first differing bit, with unit signs.
#include "gap_segment.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
using namespace std;

constexpr U scale = U{1} << 32;
struct Group {
    U count=0, best=~U{}, second=~U{}, e=0, gap=0;
    void add(U d, U right, U g) {
        ++count;
        if (d >= second) return;
        if (d < best) {
            second=best;
            best=d; e=right; gap=g;
        } else second=d;
    }
};

// Compare on the common denominator 2^96.
__uint128_t score(U d, U m) {
    return __uint128_t(d) << (64-m);
}

void run(U j) {
    U x=U{1}<<j, first=(12*x+4)/5, last=27*x/10, cap=j*j;
    Group groups[3][65];
    constexpr U span=U{1}<<19;
    for (U left=first; left<=last; left+=span) {
        U right=min(left+span-1,last), start=max(first,left-cap);
        auto tail=segment(start-64,right-start+1+64+96);
        vector<U> label(tail.size());
        U a=0,s=0;
        for (U i=0; i<tail.size(); ++i) {
            a=2*a+tail[i]/2; // unsigned wrap is reduction modulo 2^64
            label[i]=a;
        }
        for (U i=tail.size(); i-->0;) {
            U v=tail[i]/2;
            tail[i]=s;
            s=(s+scale*v)>>1;
        }
        for (U e=left; e<=right; ++e) {
            U i=e-start+64;
            for (U g=1; g<=min(cap,e-first); ++g) {
                U z=label[i]^label[i-g];
                assert(z); // no pair still agrees at bit 64
                U m=1+__builtin_ctzll(z);
                U d=max(tail[i],tail[i-g])-min(tail[i],tail[i-g]);
                groups[g==1 ? 0 : g<=j ? 1 : 2][m].add(d,e,g);
            }
        }
    }
    U gaps[]={1,j,cap};
    for (U h=0; h<3; ++h) for (U limit:{U{1},j,U{64}}) {
        Group* winner=nullptr;
        U total=0, m=0, max_m=0;
        for (U b=0; b<=h; ++b) for (U t=1; t<=limit; ++t) {
            auto &r=groups[b][t];
            if (!r.count) continue;
            total+=r.count;
            max_m=max(max_m,t);
            if (!winner || score(r.best,t)<score(winner->best,m)) {
                winner=&r;
                m=t;
            }
        }
        assert(winner);
        U rival=0, rival_m=0;
        for (U b=0; b<=h; ++b) for (U t=1; t<=limit; ++t) {
            auto &r=groups[b][t];
            U d=(&r==winner ? r.second : r.best);
            if (d==~U{}) continue;
            assert(d>2);
            if (!rival_m || score(d-2,t)<score(rival-2,rival_m)) {
                rival=d; rival_m=t;
            }
        }
        assert(rival_m && score(winner->best+2,m)<score(rival-2,rival_m));
        U e=winner->e, g=winner->gap, k=x, prime=0;
        for (; k<=21*x/20; ++k) {
            U y=e-k, z=y-g;
            if (y%4==3 && phi_trial(y)==y-1 && phi_trial(z)%4==0) prime=y;
            else if (z%4==3 && phi_trial(z)==z-1 && phi_trial(y)%4==0) prime=z;
            if (prime) break;
        }
        assert(prime);
        cout<<j<<'\t'<<gaps[h]<<'\t'<<limit<<'\t'<<total<<'\t'<<max_m<<'\t'
            <<e<<'\t'<<g<<'\t'<<m<<'\t'<<winner->best<<'\t'<<rival<<'\t'
            <<rival_m<<'\t'<<k<<'\t'<<prime<<'\n';
    }
    cout.flush();
}

int main() {
    cout<<"j\tmax_gap\tm_cap\tcount\tmax_m\te\tgap\tm\tdelta32\trival32\trival_m\tK\tprime\n";
    for (U j=11; j<=25; ++j) run(j);
}
