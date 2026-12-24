// Find visible returns on three positive and three negative centers.
// The independent verifier six.py uses exact bounds for all reported hits.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <tuple>
#include <vector>

using namespace std;
constexpr int64_t unit = int64_t{1} << 40;

struct Triple {
    int64_t tail;
    int32_t key;
    uint16_t i, j, k;

    bool operator<(const Triple &other) const {
        return tie(key, tail, i, j, k) <
               tie(other.key, other.tail, other.i, other.j, other.k);
    }
};

bool disjoint(const Triple &u, const Triple &v) {
    for (int i : {u.i, u.j, u.k})
        if (i == v.i || i == v.j || i == v.k) return false;
    return true;
}

bool scan(int X) {
    const int lo = (24 * X + 9) / 10, hi = 27 * X / 10, modulus = 2 * X;
    vector<int> a(3 * X + 100), prefix(a.size());
    vector<int64_t> tail(a.size());
    for (int p = 1; p < int(a.size()); ++p) a[p] = p;
    for (int p = 2; p < int(a.size()); ++p)
        if (a[p] == p)
            for (int j = p; j < int(a.size()); j += p) a[j] -= a[j] / p;
    for (int i = 3; i < int(a.size()); ++i) {
        a[i] /= 2;
        prefix[i] = (2 * prefix[i - 1] + a[i]) % modulus;
    }
    for (int i = int(tail.size()) - 2; i >= 2; --i)
        tail[i] = (unit * a[i + 1] + tail[i + 1]) / 2;

    auto W = [&](int i) { return 2 * a[i] + a[i + 1]; };
    vector<Triple> data;
    // Work in bands of W to limit storage. Stop at the first success.
    const int width = max(16, 128 * 2048 / X * 2048 / X);
    for (int band = 6 * X; band < 12 * X; band += width) {
        data.clear();
        for (uint16_t i = lo; i <= hi; ++i) {
            for (uint16_t j = i + 1; j <= hi; ++j) {
                for (uint16_t k = j + 1; k <= hi; ++k) {
                    int w = W(i) + W(j) + W(k);
                    if (w < band || w >= band + width) continue;
                    int label = prefix[i - 1] + prefix[j - 1] + prefix[k - 1];
                    int key = w * modulus + label % modulus;
                    data.push_back({tail[i - 1] + tail[j - 1] + tail[k - 1],
                                    key, i, j, k});
                }
            }
        }
        sort(data.begin(), data.end());
        for (auto p = data.begin(); p != data.end(); ++p) {
            for (auto q = p + 1; q != data.end() && q->key == p->key; ++q) {
                int64_t gap = q->tail - p->tail;
                if (gap >= unit / X - 30) break;
                if (gap < 30 || !disjoint(*p, *q)) continue;
                auto diff = [&](int r) {
                    return a[p->i - r] + a[p->j - r] + a[p->k - r] -
                           a[q->i - r] - a[q->j - r] - a[q->k - r];
                };
                if (diff(0) % 2 == 0) continue;
                for (int K = X; K <= 103 * X / 100; ++K) {
                    if (diff(K + 1) % 2 == 0) continue;
                    cout << X << ' ' << K << ' ' << p->i << ' ' << p->j
                         << ' ' << p->k << ' ' << q->i << ' ' << q->j
                         << ' ' << q->k << '\n';
                    return true;
                }
            }
        }
    }
    return false;
}

int main() {
    for (int X = 128; X <= 4096; X *= 2)
        if (!scan(X)) return 1;
}
