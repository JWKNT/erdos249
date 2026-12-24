// Equal new half-totients at two consecutive depths with unit coefficients.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <numeric>
#include <vector>
using namespace std;
using I = __int128_t;

void decimal(I n) {
    if (n >= 10) decimal(n/10);
    cout << int(n % 10);
}

int depth(int u, int v, const vector<int>& phi) {
    for (int K=(v+2)/3; K+4<=u-K; ++K) {
        int p=u-K;
        if (p%4==3 && phi[p]==p-1 && phi[v-K]%4==0) return K;
    }
    return -1;
}

void scan(int j, const vector<int>& phi, ostream& hits) {
    const int X = 1 << j, N = X/4;
    vector<int> next(N), head(X, -1), label(N);
    vector<I> tail(N);
    // Endpoints X <= i < 5X/4. Record P_i mod X.
    int t = 0;
    for (int i = X-j+1; i < X+N; ++i) {
        t = (2*t + phi[i]/2) & (X-1);
        if (i >= X) label[i-X] = t;
    }
    // T_i is exactly the next 64 terms of 2^64 s_i.
    I T = 0;
    for (int i = X+N+63; i >= X; --i) {
        if (i+65 <= X+N+64) T -= phi[i+65]/2;
        assert(T >= 0 && T%2 == 0);
        T = (T>>1) + (I(phi[i+1]/2)<<63);
        if (i < X+N) tail[i-X] = T;
    }

    I best = I(1)<<125;
    int u = -1, v = -1, m = 0;
    long long pairs = 0, splits = 0, half = 0, target = 0;
    auto save = [&](int i, int k, int level) {
        int d = depth(i,k,phi);
        assert(d>0);
        hits<<j<<'\t'<<i<<'\t'<<k<<'\t'<<level<<'\t'<<d<<'\n';
    };
    for (int e = 0; e < N; ++e) {
        int a = phi[X+e+1]/2;
        for (int f = head[a]; f >= 0; f = next[f]) {
            pairs++;
            int delta = label[e]^label[f];
            if (!delta) {
                auto prefix = [&](int n) {
                    uint64_t r=0;
                    for (int i=n-63;i<=n;i++) r=2*r+phi[i]/2;
                    return r;
                };
                uint64_t x = prefix(X+e)^prefix(X+f);
                assert(x);
                cerr<<j<<'\t'<<X+f<<'\t'<<X+e<<'\t'<<1+__builtin_ctzll(x)<<endl;
                int level=1+__builtin_ctzll(x);
                I gap=tail[e]-tail[f];
                if (gap<0) gap=-gap;
                // All observed levels here are <= 29.
                assert(level<=60 && j*(gap+X) < (I(1)<<(64+level)));
                save(X+f,X+e,level);
                continue;
            }
            ++splits;
            int b = 1 + __builtin_ctz(delta);
            I gap = tail[e] - tail[f];
            if (gap < 0) gap = -gap;
            I upper = (gap+X)<<(j-b);
            I cutoff = I(1)<<(64+j);
            if (2*upper < cutoff) ++half;
            else assert(2*(gap-X) >= (I(1)<<(64+b)));
            if (j*upper < cutoff) {
                ++target;
                save(X+f,X+e,b);
            }
            else assert(j*(gap-X) >= (I(1)<<(64+b)));
            if (upper < best) {
                best = upper;
                u = X+f;
                v = X+e;
                m = b;
            }
        }
        next[e] = head[a];
        head[a] = e;
    }
    assert(u > 0 && v > u);
    int K=depth(u,v,phi);
    assert(K>0 && v-K <= 2*K+2);
    cout<<j<<'\t'<<pairs<<'\t'<<splits<<'\t'<<half<<'\t'<<target
        <<'\t'<<u<<'\t'<<v<<'\t'<<K<<'\t'<<m<<'\t'<<phi[u+1]<<'\t';
    decimal(best);
    cout<<endl;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    ofstream hits(argv[1]);
    if (!hits) return 3;
    hits<<"logX\ti\tk\tlevel\tK\n";
    constexpr int last=24, limit=5*(1<<(last-2))+64;
    vector<int> phi(limit+1);
    iota(phi.begin(),phi.end(),0);
    for (int p=2;p<=limit;++p) if (phi[p]==p) {
        for (int i=p;i<=limit;i+=p) phi[i]-=phi[i]/p;
    }
    cerr<<"logX\ti\tk\tlevel"<<endl;
    cout<<"logX\tpairs\tsplits\tunder_half\tunder_1_over_j\ti\tk\tK\tlevel\tphi_next\tupper"<<endl;
    for (int j=11;j<=last;++j) scan(j,phi,hits);
    hits.close();
    return hits ? 0 : 4;
}
