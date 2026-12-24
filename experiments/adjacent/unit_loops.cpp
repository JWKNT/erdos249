// c++ -O3 -std=c++17 -Wall -Wextra unit_loops.cpp -o /tmp/unit_loops
#include "loop_sample.hpp"

struct Gap {
    U distance;
    Index x,y;
    bool operator<(const Gap& g) const {
        return tie(distance,x,y)<tie(g.distance,g.x,g.y);
    }
};

void scan(int j, int k, Index R) {
    LoopSample sample(j,k,R);
    const auto& order=sample.order;
    const auto& tail=sample.tail;
    const auto& word=sample.word;
    const U mask=sample.mask;
    const Index n=sample.n;
    vector<Gap> gaps;
    for(Index i=1;i<n;i++) {
        Index x=order[i-1],y=order[i];
        if (((word[x]^word[y])&mask)==0) gaps.push_back({tail[y]-tail[x],x,y});
    }
    sort(gaps.begin(),gaps.end());
    Forest f(n+R);
    Index seen=0;
    for(auto [distance,x,y]:gaps) {
        ++seen;
        I d=0;
        for(Index r=0;r<=R;r++) {
            if (r) d=2*d+I(sample.a(x+r))-I(sample.a(y+r));
            I defect=f.link(x+r,y+r,d,r);
            if (!defect) continue;
            auto loop=f.loop(x+r,y+r,r);
            sample.report(loop,seen,distance,defect);
            return;
        }
    }
    assert(false);
}

int main() {
    cout<<"j\tk\tR\trank\tthreshold32\tlength\tv2\tm\te\tf\tdiff32\tK\tloop\n";
    for(int j=12;j<=22;j++) {
        int k=0;
        while((1<<(k+1))<=j) ++k;
        for(int b:{0,k}) for(int r:{1,4,j}) scan(j,b,r);
    }
}
