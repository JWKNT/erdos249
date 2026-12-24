// Search for two primes at opposite-parity offsets and a path clean modulo 3.
#include "loop_sample.hpp"
#include <array>

constexpr Index none=Index(-1);
struct Edge {
    U distance;
    Index x,y,r;
    bool operator<(const Edge& b) const {
        return tie(distance,r,x,y)<tie(b.distance,b.r,b.x,b.y);
    }
};

// No path compression. At threshold t, follow exactly the links made by then.
struct History {
    vector<Index> parent, size;
    vector<U> joined;
    explicit History(Index n): parent(n), size(n,1), joined(n,0) {
        iota(parent.begin(),parent.end(),0);
    }
    Index root(Index x,U t) const {
        while(parent[x]!=x && joined[x]<=t) x=parent[x];
        return x;
    }
    bool link(Index x,Index y,U t) {
        Index a=root(x,t), b=root(y,t);
        if (a==b) return false;
        if (size[a]>size[b]) swap(a,b);
        parent[a]=b;
        size[b]+=size[a];
        joined[a]=t;
        return true;
    }
};

struct Probe {
    Index i,offset;
    Index prime() const {return i+offset;} // Relative to sample.base
};
struct Recent {
    Index stamp=0;
    Probe last{none,0}, other{none,0};
    void add(Probe z, Index s) {
        if(stamp!=s) {
            stamp=s;
            last=other={none,0};
        }
        if(last.prime()!=z.prime()) other=last;
        last=z;
    }
};

void scan(int j,int k,Index R) {
    LoopSample sample(j,k,R);
    const auto& tail=sample.tail;
    const Index n=sample.n;
    auto label=[&](Index i){return Index(sample.word[i]&sample.mask);};
    vector<Edge> clean;
    vector<Index> prev(R+1,none);
    vector<vector<Probe>> probes(R+1);
    for(Index i:sample.order) {
        Index offset=0;
        for(Index r=0;r<=R;r++) {
            if(r && sample.a(i+r)%3!=0) {
                if(offset || sample.phi[LoopSample::before+i+r]!=sample.base+i+r-1) break;
                offset=r;
            }
            if(offset) {
                if(r>=2) probes[r].push_back({i,offset});
                continue;
            }
            Index x=prev[r];
            if(x!=none && label(x)==label(i))
                clean.push_back({tail[i]-tail[x],x+r,i+r,r});
            prev[r]=i;
        }
    }
    sort(clean.begin(),clean.end());
    History forest(n+R);
    size_t used=0;
    for(auto z:clean) if(forest.link(z.x,z.y,z.distance)) clean[used++]=z;
    clean.resize(used);

    // For fixed r, component, label and offset parity, the nearest earlier
    // start with a different prime is one of two most recent distinct primes.
    vector<array<Recent,2>> recent(n+R);
    Index clock=0;
    auto find_pair=[&](U t,Edge& found) {
        for(Index r=2;r<=R;r++) {
            clock+=Index(sample.mask)+1;
            for(Probe z:probes[r]) {
                Index stamp=clock+label(z.i);
                auto& bin=recent[forest.root(z.i+r,t)];
                Index h=z.offset&1;
                const Recent& prev=bin[h^1];
                if(prev.stamp==stamp) {
                    auto w=prev.last.prime()==z.prime() ? prev.other : prev.last;
                    if(w.i!=none && tail[z.i]-tail[w.i]<=t) {
                        found={tail[z.i]-tail[w.i],w.i+r,z.i+r,r};
                        return true;
                    }
                }
                bin[h].add(z,stamp);
            }
        }
        return false;
    };
    U lo=0,hi=*max_element(tail.begin(),tail.end());
    Edge probe{};
    if(!find_pair(hi,probe)) {
        cerr<<"no path "<<j<<" "<<k<<" "<<R<<endl;
        return;
    }
    while(lo<hi) {
        U mid=(lo+hi)/2;
        if(find_pair(mid,probe)) hi=mid;
        else lo=mid+1;
    }
    bool hit=find_pair(lo,probe);
    assert(hit);
    if(!hit) return;
    assert(!lo || !find_pair(lo-1,probe));
    Forest path(n+R);
    Index count=0;
    for(auto z:clean) {
        if(z.distance>lo) break;
        path.link(z.x,z.y,0,z.r);
        count++;
    }
    auto loop=path.loop(probe.x,probe.y,probe.r);
    sample.report(loop,count,lo,0,true);
}

int main() {
    cout<<"j\tk\tR\tlinks\tthreshold32\tlength\tv2\tm\te\tf\tdiff32\tK\tloop\n";
    for(int j=12;j<=22;j++) {
        int k=0;
        while((1<<(k+1))<=j) ++k;
        for(int b:{0,k}) for(int r:{2,4,j}) scan(j,b,r);
    }
}
