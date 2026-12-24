// Exhaust the four-center translation test on full dyadic intervals.
// Default output: summary by interval. Use --hits for every witness.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;

struct Row {
    u32 r1, r2, d, n1, n2;
    auto key() const { return std::tie(r1, r2, d); }
    bool operator<(const Row& b) const {
        return std::tie(r1, r2, d, n1, n2)
             < std::tie(b.r1, b.r2, b.d, b.n1, b.n2);
    }
};

static u64 choose2(u64 n) { return n < 2 ? 0 : n * (n - 1) / 2; }

static void scan(unsigned j, const std::vector<u32>& phi, bool show_hits) {
    const u32 x = u32(1) << j;
    std::vector<u32> centers(x);
    std::iota(centers.begin(), centers.end(), x);
    auto left = [&](u32 n) { return phi[n - 1]; };
    std::sort(centers.begin(), centers.end(),
              [&](u32 a, u32 b) { return left(a) < left(b); });

    u64 left_pairs = 0;
    for (u32 i = 0, end; i < x; i = end) {
        end = i + 1;
        while (end < x && left(centers[i]) == left(centers[end])) ++end;
        left_pairs += choose2(end - i);
    }
    std::vector<Row> rows;
    rows.reserve(left_pairs);
    for (u32 i = 0; i < x; ++i) {
        for (u32 k = i + 1; k < x && left(centers[i]) == left(centers[k]); ++k) {
            u32 a = centers[i], b = centers[k];
            if (phi[a] == phi[b] || phi[a + 1] == phi[b + 1]) continue;
            if (phi[a] < phi[b]) std::swap(a, b);
            rows.push_back({phi[a + 1], phi[b + 1], phi[a] - phi[b], a, b});
        }
    }
    std::sort(rows.begin(), rows.end());
    u64 keys = 0, repeated = 0, matches = 0, different = 0, hits = 0;
    std::array<u32, 4> example{};
    for (std::size_t begin = 0, end; begin < rows.size(); begin = end) {
        end = begin + 1;
        while (end < rows.size() && rows[begin].key() == rows[end].key()) ++end;
        ++keys;
        repeated += end - begin >= 2;
        matches += choose2(end - begin);
        for (std::size_t i = begin; i < end; ++i) {
            for (std::size_t k = i + 1; k < end; ++k) {
                auto [r1, r2, d, a, b] = rows[i];
                u32 c = rows[k].n1, e = rows[k].n2;
                if (left(a) == left(c)) continue;
                ++different;
                if (phi[a] == phi[c] || phi[a] == phi[e] ||
                    phi[b] == phi[c] || phi[b] == phi[e]) continue;
                if (left(a) > left(c)) {
                    std::swap(a, c);
                    std::swap(b, e);
                }
                if (++hits == 1) example = {a, b, c, e};
                if (show_hits) {
                    std::cout << j << '\t' << a << '\t' << b << '\t' << c << '\t' << e
                              << '\t' << left(a) << '\t' << left(c) << '\t' << r1
                              << '\t' << r2 << '\t' << d << '\n';
                }
            }
        }
    }
    if (!show_hits) {
        std::cout << j << '\t' << left_pairs << '\t' << rows.size() << '\t' << keys
                  << '\t' << repeated << '\t' << matches << '\t' << different
                  << '\t' << hits;
        for (u32 n : example) std::cout << '\t' << n;
        std::cout << '\n';
    }
}

int main(int argc, char** argv) {
    constexpr unsigned max_j = 18;
    const bool show_hits = argc == 2 && std::string(argv[1]) == "--hits";
    if (argc != 1 && !show_hits) {
        std::cerr << "Usage: translate [--hits]\n";
        return 2;
    }
    const u32 limit = u32(2) << max_j;
    std::vector<u32> phi(limit + 1);
    std::iota(phi.begin(), phi.end(), u32(0));
    for (u32 p = 2; p <= limit; ++p)
        if (phi[p] == p)
            for (u32 n = p; n <= limit; n += p) phi[n] -= phi[n] / p;
    if (show_hits)
        std::cout << "j\tn1\tn2\tn3\tn4\tleft1\tleft2\tright1\tright2\td\n";
    else
        std::cout << "j\tleft_pairs\trows\tkeys\trepeated_keys\tkey_matches"
                     "\tdifferent_left\thits\tn1\tn2\tn3\tn4\n";
    for (unsigned j = 10; j <= max_j; ++j) scan(j, phi, show_hits);
}
