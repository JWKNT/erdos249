// Generate disjoint collisions with an adjacent prime and a common odd depth.
// clang++ -std=c++20 -O3 lift_scan.cpp -o /tmp/lift_scan
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>

using namespace std;
using U = uint64_t;
constexpr int limit = (1 << 26) + 100;
vector<unsigned> phi(limit);

struct Point {
    int n;
    unsigned totient;
    U early, late;
};

struct Edge {
    int p, m, b, c;
    U r;
    int n, v;
    auto key() const { return tie(p, m, b, c, r); }
    bool operator<(const Edge& e) const {
        if (key() != e.key()) return key() < e.key();
        return tie(n, v) < tie(e.n, e.v);
    }
};

void compare(int j, int D, const Edge& a, const Edge& b) {
    int n = a.n, v = a.v, y = b.n, z = b.v;
    if (n == y || n == z || v == y || v == z || (n-y)%4 != 0) return;
    int lo = min({n,v,y,z}), hi = max({n,v,y,z});
    int start = max(1 << j, (hi-1)/3);
    int end = min((lo-5)/2, start + 10000);
    for (int K = start+(n-start)%4; K <= end; K += 4) {
        if (phi[n-1-K] == unsigned(n-2-K) && phi[y-1-K] == unsigned(y-2-K)
                && phi[v-1-K]%4 == 0 && phi[z-1-K]%4 == 0) {
            cout << j << '\t' << D << '\t' << a.p << '\t' << a.m << '\t'
                 << n << '\t' << v << '\t' << y << '\t' << z << '\t' << K << '\n';
            break;
        }
    }
}

void scan(int j) {
    int lo = (2 << j)+32, hi = 4 << j;
    vector<Point> points;
    U word = 0;
    for (int i = lo-80; i < hi; ++i) {
        word = 2*word + phi[i]/2;
        if (i >= lo-1 && phi[i] == unsigned(i-1))
            points.push_back({i+1, phi[i+1], word, word});
    }
    sort(points.begin(), points.end(), [](const Point& x, const Point& y) {
        return tie(x.totient,x.n) < tie(y.totient,y.n);
    });
    for (int D = 0; D <= j+2; ++D) {
        vector<Edge> edges;
        for (auto& x : points) x.late = 2*x.late + phi[x.n+D]/2;
        if (D < j-4) continue;
        for (size_t i = 0; i < points.size(); ++i) {
            const auto& a = points[i];
            for (size_t k = i+1; k < points.size() && points[k].totient == a.totient; ++k) {
                const auto& b = points[k];
                const int m = countr_zero(unsigned(b.n-a.n));
                if (m > 10) continue;
                int A = 1 << m;
                if ((a.early-b.early) % A != U(A/2)) continue;
                auto visit = [&](const Point& x, const Point& y) {
                    int g = gcd(x.n+D+1, y.n+D+2);
                    if (g <= D+2) return;
                    auto emit = [&](int p) {
                        if (p <= D+2) return;
                        edges.push_back({p, m, int(x.early%A), int(y.early%A),
                            (x.late-y.late) % (U(1) << (D+1+m)), x.n, y.n});
                    };
                    for (int d = 2; d*d <= g; ++d) {
                        if (g%d) continue;
                        emit(d);
                        do { g /= d; } while (g%d == 0);
                    }
                    emit(g);
                };
                visit(a,b);
                visit(b,a);
            }
        }
        sort(edges.begin(), edges.end());
        for (size_t i = 0; i < edges.size(); ++i)
            for (size_t k = i+1; k < edges.size() && edges[i].key() == edges[k].key(); ++k)
                compare(j, D, edges[i], edges[k]);
        cout.flush();
    }
}

int main() {
    iota(phi.begin(), phi.end(), 0u);
    for (int p = 2; p < limit; ++p)
        if (phi[p] == unsigned(p))
            for (int n = p; n < limit; n += p) phi[n] -= phi[n]/p;
    cout << "j\tD\tp\tm\tn\tv\ty\tz\tK\n";
    for (int j = 19; j <= 24; ++j) scan(j);
}
