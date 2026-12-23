// C++17. Scan all signs at the quadratic modulus with one fixed endpoint.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using std::uint32_t;
using std::uint64_t;

static uint64_t mix(uint64_t v) {
    v ^= v >> 30;
    v *= UINT64_C(0xbf58476d1ce4e5b9);
    v ^= v >> 27;
    v *= UINT64_C(0x94d049bb133111eb);
    return v ^ (v >> 31);
}

static void scan(int s, const std::vector<uint32_t>& phi) {
    const uint32_t x = uint32_t(1) << s;
    const uint32_t center = 5*x/2, lo = 11*x/5+1, hi = 14*x/5;
    const uint64_t mod = uint64_t(x)*x, mask = mod-1;
    std::vector<uint64_t> label(hi-lo+1);
    uint64_t value = 0;
    for (uint32_t i=lo-2*s+1; i<=hi; ++i) {
        value = (2*value + phi[i]/2) & mask;
        if (i>=lo) label[i-lo] = value;
    }
    const uint64_t target = (mod/2-label[center-lo]) & mask;
    // Linear probing. Every endpoint gets a slot, even if its label repeats.
    std::vector<uint32_t> index(2*x);
    const uint32_t last = 2*x-1;
    unsigned total=0, working=0, start=0, one=0;
    for (uint32_t i=lo; i<=hi; ++i) {
        if (i==center) continue;
        const auto a = label[i-lo];
        for (const int si : {-1,1}) {
            const auto b = target - si*a;
            for (const int sj : {-1,1}) {
                const uint64_t need = sj*b & mask;
                for (uint32_t h=mix(need)&last; index[h]; h=(h+1)&last) {
                    const uint32_t j=index[h];
                    if (label[j-lo]!=need) continue;
                    ++total;
                    uint32_t first=0, unit=0;
                    int64_t pairing=0;
                    for (uint32_t k=x; k<=21*x/20; ++k) {
                        const int64_t f = int64_t(phi[center-k]/2)
                            +si*int64_t(phi[i-k]/2)+sj*int64_t(phi[j-k]/2);
                        if ((f&1) && !first) {first=k; pairing=f;}
                        if (f==1 || f==-1) {unit=k; break;}
                    }
                    working += first!=0;
                    start += first==x;
                    one += unit!=0;
                    std::cout<<s<<'\t'<<center<<'\t'<<si*int64_t(i)<<'\t'
                             <<sj*int64_t(j)<<'\t'<<first<<'\t'<<pairing
                             <<'\t'<<unit<<'\n';
                }
            }
        }
        uint32_t slot = mix(a)&last;
        while (index[slot]) slot=(slot+1)&last;
        index[slot]=i;
    }
    std::cerr<<s<<'\t'<<total<<'\t'<<working<<'\t'<<start<<'\t'<<one<<'\n';
}

int main(int argc,char** argv) {
    const int top = argc==2 ? std::atoi(argv[1]) : 24;
    if (top<8 || top>26) return 2;
    const uint32_t limit = 14*(uint32_t(1)<<top)/5;
    std::vector<uint32_t> phi(limit+1);
    for (uint32_t i=1; i<=limit; ++i) phi[i]=i;
    for (uint32_t p=2; p<=limit; ++p)
        if (phi[p]==p)
            for (uint32_t j=p; j<=limit; j+=p) phi[j]-=phi[j]/p;
    std::cout<<"s\tcenter\tsigned_i\tsigned_j\tfirst_odd_K\tF0\tfirst_unit_K\n";
    std::cerr<<"s\ttriples\todd_somewhere\todd_at_X\tunit_somewhere\n";
    for (int s=8; s<=top; ++s) scan(s,phi);
}
