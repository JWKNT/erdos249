#pragma once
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

struct LoopSample {
    static constexpr Index before=64;
    int j,k;
    Index R,X,base,n;
    U mask;
    vector<U> phi,word,tail;
    vector<Index> order;
    U a(Index i) const {return phi[before+i]/2;}

    LoopSample(int j, int k, Index R): j(j), k(k), R(R) {
        X=Index(1)<<j;
        base=(12*X+4)/5;
        n=27*X/10-base+1;
        const Index digits=32;
        phi=segment(base-before, before+n+R+100);
        word.resize(n); tail.resize(n);
        U w=0, t=0;
        for(Index i=0;i<before+n;i++) {
            w=2*w+phi[i]/2;
            if(i>=before) word[i-before]=w;
        }
        for (Index i=phi.size()-before;i-->0;) {
            if (i<n) tail[i]=t;
            t=(t+(a(i)<<digits))>>1;
        }
        mask=(U(1)<<k)-1;
        order.resize(n);
        iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](Index i,Index l) {
            return make_tuple(word[i]&mask,tail[i],i)<make_tuple(word[l]&mask,tail[l],l);
        });
    }

    void report(const vector<pair<Index,Index>>& loop, Index seen, U distance,
                I defect, bool prime_pair=false) const {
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
        assert(checksum && (prime_pair ? checksum%3!=0 : checksum==defect));
        int v=0;
        I u=checksum<0 ? -checksum : checksum;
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
    }
};
