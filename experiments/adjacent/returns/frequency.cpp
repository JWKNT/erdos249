// Finite experiments for chen-frequency.md. No floating point arithmetic.
// c++ -std=c++17 -O3 frequency.cpp -o frequency && ./frequency
#ifdef NDEBUG
#error "Build with assertions enabled"
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string_view>
#include <vector>

using i64 = std::int64_t;
using u64 = std::uint64_t;
constexpr i64 unit = i64(1) << 32;
struct Edge {
    int n, v, residue;
    int gap() const { return n-v; }
};

int valuation(u64 n) {
    assert(n);
    return __builtin_ctzll(n);
}

// Count all wide R=5 pairs with the same lower position as one_depth.py.
// Both tails here have scaled error in [0,2), so differences have
// absolute error below 2 in units of 2^-32.
void compare_depth(const std::vector<Edge>& edges, const std::vector<int>& a,
                   const std::vector<i64>& tail, int lo, int X) {
    const int M=11*X/4, u=12250463;
    assert(a[u]%2 && 2*a[u]==u-1 && edges.size()==3444);
    int count=0, hits[17]={}, walks=0;
    int last=-1;
    i64 best=unit;
    Edge example{};
    i64 nearest=0;
    for (auto edge : edges) {
        int g=edge.gap();
        if (g-last==4) ++walks;
        last=g;
        if (a[u+g]%2) continue;
        for (int i : {edge.v,M}) {
            int K=i-1-u;
            assert(K+7<=u && u+g<=2*K+2 && u+g+K+1==i+g);
        }
        ++count;
        i64 value=tail.at(M+g-lo)-tail.at(M-lo);
        i64 j=(std::abs(value)+unit/2)/unit * (value<0 ? -1 : 1);
        i64 err=std::abs(value-j*unit);
        for (int s=2; s<=16; ++s) {
            i64 threshold=unit>>s;
            assert(std::abs(err-threshold)>2);
            hits[s]+=err<threshold;
        }
        // P_(i-1) has the parity of a_(i-1).
        if (std::abs(j)%2 && (a[M+g-1]-a[M-1])%2==0 && err<best) {
            best=err;
            nearest=j;
            example=edge;
        }
    }
    assert(walks==19 && best<unit/2);
    std::cout << "shared position " << u << " pairs " << count
              << " depth " << M-1-u << '\n';
    for (int s=2; s<=16; ++s)
        std::cout << s << '\t' << hits[s] << '\n';
    std::cout << "odd rounding with even prefix difference, n v gap J upper_error_times_2^32\n"
              << example.n << ' ' << example.v << ' ' << example.gap() << ' '
              << nearest << ' ' << best+2 << '\n';
}

void run(int power, bool narrow, bool shared=false) {
    int X = 1 << power, lo = (24*X+9)/10, hi = 27*X/10, end = hi+96;
    if (shared) end=11*X/4+(hi-lo)+96;
    std::vector<int> a(end+1);
    std::iota(a.begin(), a.end(), 0);
    for (int p=2; p<=end; ++p)
        if (a[p]==p)
            for (int i=p; i<=end; i+=p) a[i] -= a[i]/p;
    for (int i=3; i<=end; ++i) a[i] /= 2;

    // tail[i-lo] is the floor of 2^32 times the tail ending at end.
    // Rounding down commutes with the next integer addition and halving.
    // The omitted positive remainder through i=hi is below one unit
    // of the scaled representation, so its error is always in [0,2).
    std::vector<i64> tail(end-96-lo+1);
    i64 t = 0;
    for (int i=end; i>=lo; --i) {
        t = (t + unit*a[i])/2;
        if (i<=end-96) tail[i-lo] = t;
    }
    std::vector<u64> prefix(hi-lo+1);
    u64 p = 0;
    for (int i=lo-64; i<=hi; ++i) {
        if (i>=lo) prefix[i-lo]=p;
        p = 2*p + a[i];  // low 64 bits
    }
    std::vector<int> head(5*X), prev(hi-lo+1);
    int eligible = 0;
    for (int n=lo; n<=hi; ++n) {
        if (valuation(a[n])>=(narrow ? 6 : 10) || valuation(a[n+1])>=(narrow ? 6 : 10)) continue;
        ++eligible;
        int w = 2*a[n]+a[n+1];
        prev[n-lo] = head[w];
        head[w] = n;
    }
    head.clear();
    head.shrink_to_fit();

    for (int R : {4, 5, 6}) {
        if (shared && R!=5) continue;
        int mod = 1 << R;
        std::vector<bool> used(hi-lo+1);
        std::vector<Edge> edges;
        for (int n=lo; n<=hi; ++n) {
            u64 pn = prefix[n-lo];
            if (pn%2 || !pn || valuation(pn)>(narrow ? R-1 : 10) || used[n-lo]) continue;
            for (int v=prev[n-lo]; v; v=prev[v-lo]) {
                if (used[v-lo] || (n-v)%4) continue;
                u64 z = pn-prefix[v-lo];
                int A = a[n]-a[v];
                if (!z || z%mod || valuation(z)>61 || !A ||
                    valuation(std::abs(A))>=(narrow ? R-1 : R) ||
                    !prefix[v-lo] || valuation(prefix[v-lo])!=valuation(pn)) continue;
                assert(2*A+a[n+1]-a[v+1]==0);
                assert(valuation(2*z+u64(A))==valuation(std::abs(A)));
                assert(valuation(4*z)==valuation(z)+2);
                i64 T = tail[n-lo]-tail[v-lo];
                i64 J = 2*((std::abs(T)+unit)/(2*unit)) * (T<0 ? -1 : 1);
                if (!J || std::abs(T-unit*J)+2 > unit/8) continue;
                // No residue beyond the evenness of J is used in matching.
                edges.push_back({n, v, int((J%mod+mod)%mod)});
                used[n-lo] = used[v-lo] = true;
                break;
            }
        }
        std::sort(edges.begin(), edges.end(), [](Edge a, Edge b){
            return a.gap()!=b.gap() ? a.gap()<b.gap() : a.n<b.n;
        });
        if (shared) {
            compare_depth(edges,a,tail,lo,X);
            return;
        }
        int groups=0, hits=0, copies=0, nonzero=0, largest=0;
        for (std::size_t j=0,k; j<edges.size(); j=k) {
            const auto base = edges[j];
            for (k=j+1; k<edges.size() && edges[k].gap()==base.gap(); ++k) {}
            if (k-j<2) continue;
            int K=X;
            while (100*K<=103*X && !((a[base.n-1-K]^a[base.v-1-K])&1)) ++K;
            assert(100*K<=103*X);
            int i=base.n-1-K, l=base.v-1-K;
            bool different=false;
            for (auto h=j; h<k; ++h) {
                int depth = K+edges[h].n-base.n;
                assert(edges[h].v-1-depth==l && edges[h].n-1-depth==i);
                assert(depth+5<=l && i<=2*depth+2);
                different |= edges[h].residue!=base.residue;
                nonzero += edges[h].residue!=0;
                if(k-j>=3)
                    std::cerr << "R=" << R << " K=" << K << " depth=" << depth
                              << " n=" << edges[h].n << " v=" << edges[h].v
                              << " residue=" << edges[h].residue << '\n';
            }
            ++groups;
            hits += different;
            copies += int(k-j);
            largest = std::max(largest, int(k-j));
        }
        std::cout << (narrow ? "narrow" : "wide") << '\t' << power << '\t' << R << '\t' << eligible << '\t'
                  << edges.size() << '\t' << groups << '\t' << copies << '\t'
                  << largest << '\t' << nonzero << '\t' << hits << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc==2 && std::string_view(argv[1])=="--one-depth") {
        run(23,false,true);
        return 0;
    }
    if (argc!=1) return 1;
    std::cout << "band\tlog2X\tR\tsites\tpairs\tgaps\tcopies\tmax_copies\tnonzero\tsplit_gaps\n";
    for (bool narrow : {true, false})
        for (int power=18; power<=23; ++power) run(power, narrow);
}
