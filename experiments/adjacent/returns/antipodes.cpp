// Scan two-position strict returns with entry at least floor(log2 n)-2.
// Output columns: floor(log2 n), entry, middle, n, v, common W, a_n-a_v.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

int main(int argc, char** argv) {
    const int e = argc == 2 ? std::atoi(argv[1]) : 20;
    if (argc > 2 || e < 9 || e > 26) {
        std::cerr << "Usage: antipodes [exclusive upper exponent, 9..26]\n";
        return 1;
    }
    const int limit = 1 << e;
    std::vector<int> a(limit + 1);
    std::iota(a.begin(), a.end(), 0);
    for (int p = 2; p <= limit; ++p) {
        if (a[p] == p) {
            for (int i = p; i <= limit; i += p) a[i] -= a[i] / p;
        }
    }
    for (int i = 3; i <= limit; ++i) a[i] /= 2;

    for (int h = 8; h < e; ++h) {
        const int x = 1 << h, lo = x - x/4, hi = 2*x;
        std::vector<std::uint64_t> prefix(hi-lo);
        std::vector<int> head(3*x), prev(hi-lo);
        // Unsigned overflow computes residues modulo 2^64. Sixty-four
        // terms before the first site suffice to initialize the recurrence.
        std::uint64_t p = 0;
        for (int i = lo-64; i < lo; ++i) p = 2*p + a[i];
        for (int n = lo; n < hi; ++n) {
            const int w = 2*a[n] + a[n+1];
            prefix[n-lo] = p;
            if (n >= x) {
                // Linked lists in decreasing index order, one per exact W.
                for (int v = head[w]; v && 7LL*n <= 10LL*v; v = prev[v-lo]) {
                    const int d = a[n] - a[v];
                    if (!d) continue;
                    const auto diff = p - prefix[v-lo];
                    if (!diff) {
                        std::cerr << "Need more than 64 bits at " << n << ' ' << v << '\n';
                        return 2;
                    }
                    const int m = 1 + __builtin_ctzll(diff);
                    const int r = 1 + __builtin_ctz(std::abs(d));
                    if (m >= h-2 && m > r) {
                        std::cout << h << ' ' << m << ' ' << r << ' ' << n << ' '
                                  << v << ' ' << w << ' ' << d << '\n';
                    }
                }
            }
            prev[n-lo] = head[w];
            head[w] = n;
            p = 2*p + a[n];
        }
    }
}
