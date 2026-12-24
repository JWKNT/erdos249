// C++17. Compute ranks of the four-sign rows defined in strict-bit.md.
// No next prefix bit is read. Each balanced row occurs in one orientation.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Word = std::uint64_t;
struct Pair {
    Word key;
    int i, j;
    bool operator<(const Pair &other) const { return key < other.key; }
};

// Store rows modulo 2 in one bit plane. Modulo 3 the two disjoint
// planes mark entries +1 and -1. The first nonzero entry is the pivot.
struct Basis {
    int n, width, prime, rank = 0;
    std::vector<std::vector<Word>> basis;
    Basis(int cols, int field)
        : n(cols), width((cols+63)/64), prime(field), basis(cols) {}

    void add(int i, int j, int k, int l, bool bit) {
        std::vector<Word> v(width*(prime-1));
        auto mark = [&](int a, int sign) {
            v[a/64 + (sign == 1 || prime == 2 ? 0 : width)] |= Word(1) << (a%64);
        };
        mark(i, 1); mark(j, 1); mark(k, -1); mark(l, -1);
        if (bit) mark(n-1, 1);
        for (int h = 0; h < width;) {
            Word x = v[h], y = prime == 2 ? 0 : v[h+width];
            if (!(x|y)) { ++h; continue; }
            int a = 64*h + __builtin_ctzll(x|y);
            bool neg = (y>>(a%64)) & 1;
            if (basis[a].empty()) {
                if (neg) for (int z = h; z < width; ++z) std::swap(v[z], v[z+width]);
                basis[a] = std::move(v);
                ++rank;
                return;
            }
            const auto &u = basis[a];
            if (prime == 2) {
                for (int z = h; z < width; ++z) v[z] ^= u[z];
            } else {
                for (int z = h; z < width; ++z) {
                    Word p = v[z], q = v[z+width];
                    // Subtract the pivot row times the sign of our pivot.
                    Word r = u[z+neg*width], s = u[z+(!neg)*width];
                    Word zero = ~(p|q), blank = ~(r|s);
                    v[z] = (p&blank) | (zero&s) | (q&r);
                    v[z+width] = (q&blank) | (zero&r) | (p&s);
                }
            }
        }
    }
};

void scan(int X, int M) {
    int lo = (24*X+9)/10, hi = 27*X/10, n = hi-lo+1;
    std::vector<int> a(hi+2);
    std::iota(a.begin(), a.end(), 0);
    for (int p = 2; p <= hi+1; ++p)
        if (a[p] == p)
            for (int i = p; i <= hi+1; i += p) a[i] -= a[i]/p;
    for (int i = 3; i <= hi+1; ++i) a[i] /= 2;
    std::vector<int> W(n), P(n), A(n), order(n);
    int prefix = 0;
    for (int i = 3; i <= hi; ++i) {
        if (i >= lo) {
            W[i-lo] = 2*a[i]+a[i+1];
            P[i-lo] = prefix;
            A[i-lo] = a[i];
        }
        prefix = (prefix*2+a[i])%M;
    }
    // Constant and W are independent modulo 3. Modulo 2 the three
    // columns constant, W and P are independent, bounding both ranks.
    bool diff = false;
    int seen = 0;
    for (int i = 0; i < n; ++i) {
        diff |= (W[i]-W[0])%3 != 0;
        seen |= 1 << ((W[i]&1)*2 + (P[i]&1));
    }
    assert(diff && __builtin_popcount(seen) >= 3);
    Basis two(n+1, 2), three(n, 3);
    long long rows = 0;
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int i, int j){ return W[i] < W[j]; });
    // All partners of a given first index are visited in increasing W.
    // Process strips of the pair sum to avoid storing the full table.
    std::vector<Pair> pairs;
    std::vector<int> next(n);
    std::iota(next.begin(), next.end(), 1);
    for (int top = 512; top <= 2*W[order.back()]+512; top += 512) {
        pairs.clear();
        for (int h = 0; h < n; ++h) {
            int i = order[h];
            while (next[h] < n) {
                int j = order[next[h]];
                if (W[i]+W[j] >= top) break;
                pairs.push_back({Word(W[i]+W[j])*M+(P[i]+P[j])%M, i, j});
                ++next[h];
            }
        }
        std::sort(pairs.begin(), pairs.end());
        for (size_t u = 0; u < pairs.size(); ++u) {
            auto [key, i, j] = pairs[u];
            for (size_t v = u+1; v < pairs.size() && pairs[v].key == key; ++v) {
                int k = pairs[v].i, l = pairs[v].j;
                if (i==k || i==l || j==k || j==l || A[i]+A[j]==A[k]+A[l]) continue;
                int d = P[i]+P[j]-P[k]-P[l];
                assert(d%M == 0 && d > -2*M && d < 2*M);
                if (two.rank < n-2) two.add(i, j, k, l, d!=0);
                if (three.rank < n-2) three.add(i, j, k, l, false);
                ++rows;
            }
        }
    }
    for (int i : next) assert(i == n);
    bool inconsistent = !two.basis[n].empty();
    std::cout << X << '\t' << M << '\t' << n << '\t' << rows << '\t'
              << n-three.rank << '\t' << n-two.rank+inconsistent << '\t'
              << inconsistent << std::endl;
}
int main() {
    std::cout << "X\tM\tcenters\trows\tnullity3\tnullity2\tinconsistent\n";
    for (int X = 128; X <= 32768; X *= 2) scan(X, 8*X);
    for (int X = 8192; X <= 32768; X *= 2) scan(X, X*X/512);
}
