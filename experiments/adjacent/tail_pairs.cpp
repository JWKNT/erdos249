// c++ -std=c++17 -Wall -Wextra -pedantic -O3 tail_pairs.cpp -o /tmp/tail_pairs
#include "gap_segment.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <limits>
#include <tuple>
using namespace std;

struct Row {
    U tail;
    uint32_t low, index;
    bool operator<(const Row& b) const {
        return tie(low,tail,index)<tie(b.low,b.tail,b.index);
    }
};

constexpr int digits=30;
constexpr U extra=96, before=32;
void scan(int j) {
    U x=U{1}<<j, h=pow((long double)x,0.75L), base=5*x/2, step=1;
    for (U p:primorial) if (p<=10000 && p*p*p<=x) step=p;
    auto values=segment(base-before,h+before+extra);
    vector<uint32_t> label(h);
    uint32_t word=0;
    for (U i=0;i<before+h;++i) {
        word=2*word+static_cast<uint32_t>(values[i]/2);
        if (i>=before) label[i-before]=word;
    }
    // Replace phi by the floor of 2^digits times the tail ending
    // at the right cut. Each half-totient is below 2^33.
    U acc=0;
    for (U i=values.size();i-->before;) {
        U scaled=(values[i]/2)<<digits;
        values[i]=acc;
        acc=(acc+scaled)>>1;
    }
    vector<Row> rows;
    rows.reserve(h/step+1);
    for (int m:{1,j/2,j-int(sqrt(j))}) {
        uint32_t middle=uint32_t{1}<<(m-1);
        U best=numeric_limits<U>::max(), e=0, f=0;
        for (U r=0;r<step;++r) {
            rows.clear();
            for (U i=r;i<h;i+=step)
                rows.push_back({values[i+before], label[i]&(middle-1), uint32_t(i)});
            sort(rows.begin(),rows.end());
            // Within a low-word class the closest opposite bits have
            // an adjacent pair attaining that distance in tail order.
            for (size_t l=1;l<rows.size();++l) {
                auto a=rows[l-1],b=rows[l];
                if (a.low!=b.low || !((label[a.index]^label[b.index])&middle)) continue;
                U delta=b.tail-a.tail;
                if (delta<best) {
                    best=delta;
                    e=base+min(a.index,b.index);
                    f=base+max(a.index,b.index);
                }
            }
        }
        assert(e && e<f && f<=27*x/10);
        U k=x;
        for (;k<=21*x/20;++k) {
            U p=e-k;
            if (p%4==3 && phi_trial(p)==p-1 && phi_trial(f-k)%4==0) break;
        }
        assert(k<=21*x/20);
        cout<<x<<'\t'<<h<<'\t'<<step<<'\t'<<m<<'\t'<<best<<'\t'
            <<e<<'\t'<<f<<'\t'<<k<<endl;
    }
}
int main() {
    cout<<"X\tH\tP\tm\tdelta30\te\tf\tK\n";
    for (int j=14;j<=32;++j) scan(j);
}
