// c++ -O3 -std=c++17 -Wall -Wextra unit_loops.cpp -o /tmp/unit_loops
#include "gap_segment.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <tuple>
using namespace std;
using I = __int128_t;
using Index = uint32_t;

// potential[x] - potential[parent[x]], summed along the parent chain.
struct Forest {
    vector<Index> parent, size;
    vector<I> delta;
    vector<vector<pair<Index,Index>>> edges;
    explicit Forest(Index n): parent(n), size(n,1), delta(n,0), edges(n) {
        iota(parent.begin(),parent.end(),0);
    }
    Index root(Index x) {
        if (x == parent[x]) return x;
        Index prev=parent[x];
        parent[x]=root(prev);
        delta[x]+=delta[prev];
        return parent[x];
    }
    // Impose potential[y]-potential[x] = d, with shift r in the proof.
    I link(Index x, Index y, I d, Index r) {
        Index a=root(x), b=root(y);
        d+=delta[x]-delta[y];
        if (a==b) return d;
        edges[x].push_back({y,r});
        edges[y].push_back({x,r});
        if (size[a]>size[b]) { swap(a,b); d=-d; }
        parent[a]=b;
        size[b]+=size[a];
        delta[a]=-d;
        return 0;
    }
    vector<pair<Index,Index>> loop(Index x, Index y, Index r) {
        vector<pair<Index,Index>> prev(parent.size(),{Index(-1),0});
        vector<Index> q{x};
        prev[x]={x,0};
        for (size_t j=0; j<q.size() && prev[y].first==Index(-1); ++j) {
            for (auto [t,h]:edges[q[j]]) if (prev[t].first==Index(-1)) {
                prev[t]={q[j],h};
                q.push_back(t);
            }
        }
        assert(prev[y].first!=Index(-1));
        vector<pair<Index,Index>> path{{x,r}};
        for (Index t=y;t!=x;t=prev[t].first)
            path.push_back({t,prev[t].second});
        return path;
    }
};

struct Gap {
    U distance;
    Index x,y;
    bool operator<(const Gap& g) const {
        return tie(distance,x,y)<tie(g.distance,g.x,g.y);
    }
};

void scan(int j, int k, Index R) {
    Index X=Index(1)<<j, base=(12*X+4)/5, n=27*X/10-base+1;
    const Index before=64, digits=32;
    auto phi=segment(base-before, before+n+R+100);
    auto a=[&](Index i) {return phi[before+i]/2;};
    vector<U> word(n), tail(n);
    U w=0, t=0;
    for(Index i=0;i<before+n;i++) {
        w=2*w+phi[i]/2;
        if(i>=before) word[i-before]=w;
    }
    for (Index i=phi.size()-before;i-->0;) {
        if (i<n) tail[i]=t;
        t=(t+(a(i)<<digits))>>1;
    }
    const U mask=(U(1)<<k)-1;
    vector<Index> order(n);
    iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](Index i,Index l) {
        return make_tuple(word[i]&mask,tail[i],i)<make_tuple(word[l]&mask,tail[l],l);
    });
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
            if (r) d=2*d+I(a(x+r))-I(a(y+r));
            I defect=f.link(x+r,y+r,d,r);
            if (!defect) continue;
            auto loop=f.loop(x+r,y+r,r);
            Index e=0,g=0,m=0,score=128;
            I checksum=0;
            for(size_t b=0;b<loop.size();b++) {
                auto [i,s]=loop[b];
                Index h=loop[(b+1)%loop.size()].first;
                i-=s;
                h-=s;
                I step=0;
                for(Index u=1;u<=s;u++) step=2*step+I(a(i+u))-I(a(h+u));
                checksum+=step;
                U diff=word[h]^word[i];
                if (!diff) continue;
                Index bit=__builtin_ctzll(diff)+1;
                if(bit+s<score) {score=bit+s; m=bit; e=min(i,h); g=max(i,h);}
            }
            assert(checksum==defect);
            int v=0;
            I u=defect<0 ? -defect : defect;
            while ((u&1)==0) {u/=2; ++v;}
            assert(score<=Index(v+1) && m>Index(k) && e<g);
            U K=X;
            for(;K<=21*X/20;K++) {
                U p=base+e-K;
                if(p%4==3 && phi_trial(p)==p-1 && phi_trial(base+g-K)%4==0) break;
            }
            assert(K<=21*X/20);
            U diff=tail[e]>tail[g]? tail[e]-tail[g] : tail[g]-tail[e];
            cout<<j<<'\t'<<k<<'\t'<<R<<'\t'<<seen<<'\t'<<distance<<'\t'
                <<loop.size()<<'\t'<<v<<'\t'<<m<<'\t'<<base+e<<'\t'<<base+g
                <<'\t'<<diff<<'\t'<<K<<'\t';
            for(size_t b=0;b<loop.size();b++) {
                if(b) cout<<',';
                cout<<base+loop[b].first<<':'<<loop[b].second;
            }
            cout<<endl;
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
