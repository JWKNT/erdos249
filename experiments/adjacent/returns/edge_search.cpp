// Search the examples in chen-sums.md, Section 8, and chen-tiny.md, Section 5.
// Only for candidate selection. Check tail bounds with edge_sums.py and tiny_rows.py.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Word = std::uint64_t;
constexpr int X = 1 << 20;
struct Edge {
    int n, v, increment;
    Word prefix;
    double tail;
};
struct Entry {
    int first, second;  // second = -1 for one edge
    Word prefix;
    double tail;
};

std::vector<Edge> find_edges() {
    constexpr int lo = (24*X+9)/10, hi = 27*X/10, end = hi+80;
    std::vector<int> a(end+1);
    std::iota(a.begin(), a.end(), 0);
    for (int p = 2; p <= end; ++p) {
        if (a[p] == p)
            for (int i = p; i <= end; i += p) a[i] -= a[i]/p;
    }
    for (int i = 3; i <= end; ++i) a[i] /= 2;
    std::vector<double> tail(hi-lo+1);
    double t = 0;
    for (int i = end; i >= lo; --i) {
        t = (t+a[i])/2;
        if (i <= hi) tail[i-lo] = t;
    }
    std::vector<int> head(5*X), previous(hi-lo+1);
    std::vector<Word> prefix(hi-lo+1);
    std::vector<Edge> edges;
    Word p = 0;
    for (int i = lo-64; i < lo; ++i) p = 2*p+a[i];
    for (int n = lo; n <= hi; ++n) {
        const int w = 2*a[n]+a[n+1];
        prefix[n-lo] = p;
        for (int v = head[w]; v; v = previous[v-lo]) {
            const int d = a[n]-a[v];
            const Word q = p-prefix[v-lo];  // modulo 2^64
            if (d && q && __builtin_ctzll(q) > __builtin_ctz(std::abs(d)))
                edges.push_back({n, v, d, q, tail[n-lo]-tail[v-lo]});
        }
        previous[n-lo] = head[w];
        head[w] = n;
        p = 2*p+a[n];
    }
    return edges;
}

// Look for a family with different first and middle levels.
// The verifier uses exact arithmetic on the result of this search.
void family_search(const std::vector<Edge>& edges, std::vector<Entry>& entries) {
    std::sort(entries.begin(), entries.end(), [](const Entry& x, const Entry& y) {
        return x.tail < y.tail;
    });
    std::vector<int> used;
    for (int r=2; r<=9; ++r) {
        const int m = 20-r;
        // Every retained prefix is a multiple of 64. Store only bits
        // 6 through m-1, and the low r bits of the increment.
        std::vector<int> prev(1 << (m+r-6),-1);
        double best=1e100;
        std::vector<int> chosen;
        for (int i=0; i<int(entries.size()); ++i) {
            const auto& x=entries[i];
            const int a = edges[x.first].increment + edges[x.second].increment;
            const int key = ((x.prefix>>6)&((1<<(m-6))-1)) | ((a&((1<<r)-1)) << (m-6));
            // Flip precisely the last bit in each field. The latest
            // preceding entry with this key is closest in tail value.
            const int j = prev[key ^ (1<<(m-7)) ^ (1<<(m+r-7))];
            prev[key]=i;
            if (j<0 || x.tail-entries[j].tail>=best) continue;
            const auto& y=entries[j];
            std::vector<int> z;
            for (int h : {x.first, x.second, y.first, y.second}) {
                z.push_back(edges[h].n);
                z.push_back(edges[h].v);
            }
            auto sorted=z;
            sorted.insert(sorted.end(),used.begin(),used.end());
            std::sort(sorted.begin(),sorted.end());
            if (std::adjacent_find(sorted.begin(),sorted.end())!=sorted.end()) continue;
            best=x.tail-y.tail;
            chosen=z;
        }
        std::cout<<"# "<<m<<","<<r<<" est T="<<best<<'\n'<<"(";
        for (int n : chosen) std::cout<<n<<", ";
        std::cout<<"),\n";
        used.insert(used.end(),chosen.begin(),chosen.end());
    }
}

void search(const std::vector<Edge>& edges, bool use_pairs) {
    const int bits = use_pairs ? 32 : 19;
    const Word mask = (Word(1)<<bits)-1;
    std::vector<Entry> entries;
    std::vector<int> retained;
    for (int i = 0; i < int(edges.size()); ++i) {
        const auto& x = edges[i];
        if (!use_pairs) {
            entries.push_back({i, -1, x.prefix, x.tail});
        } else if (!(x.prefix&63) && std::abs(x.tail)<25000) {
            for (int j : retained)
                entries.push_back({i, j, x.prefix+edges[j].prefix, x.tail+edges[j].tail});
            retained.push_back(i);
        }
    }
    if (use_pairs) family_search(edges, entries);
    std::sort(entries.begin(), entries.end(), [mask](const Entry& x, const Entry& y) {
        return (x.prefix&mask) < (y.prefix&mask);
    });
    double best = 1e100;
    std::vector<int> chosen;
    for (int i = 0; i < int(entries.size()); ++i) {
        const auto& x = entries[i];
        for (int j = i-1; j >= 0; --j) {
            const auto& y = entries[j];
            const Word q = x.prefix-y.prefix;
            if (q&mask) break;
            const double cost = std::abs(x.tail-y.tail);
            if (!q || cost >= best) continue;
            int d = 0;
            std::vector<int> sites;
            for (const auto* term : {&x, &y}) {
                for (int h : {term->first, term->second}) {
                    if (h < 0) continue;
                    d += (term == &x ? 1 : -1)*edges[h].increment;
                    sites.push_back(edges[h].n);
                    sites.push_back(edges[h].v);
                }
            }
            if (!d || __builtin_ctz(std::abs(d)) >= __builtin_ctzll(q)) continue;
            auto sorted = sites;
            std::sort(sorted.begin(), sorted.end());
            if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) continue;
            best = cost;
            chosen = sites;
        }
    }
    std::cout << "Matching " << bits << " bits, estimated |T| = " << best << '\n';
    for (int i = 0; i < int(chosen.size()); i += 2)
        std::cout << (i < int(chosen.size())/2 ? "+ " : "- ")
                  << chosen[i] << ' ' << chosen[i+1] << '\n';
}

int main() {
    const auto edges = find_edges();
    std::cout << edges.size() << " individually strict edges\n";
    search(edges, false);
    search(edges, true);
}
