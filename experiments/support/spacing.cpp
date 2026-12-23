// Measure concentration among distinct weighted labels at primes 3 mod 4.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using U = std::uint64_t;

void scan(int K) {
    std::vector<int> phi(3*K+3);
    std::iota(phi.begin(),phi.end(),0);
    for (int p=2;p<=3*K+2;++p) if (phi[p]==p)
        for (int n=p;n<=3*K+2;n+=p) phi[n]-=phi[n]/p;
    const U M=U(K)*K;
    std::vector<U> values;
    U w=0;
    for (int i=2*K+4-__builtin_ctzll(M);i<=3*K+2;++i) {
        w=(w+w+phi[i]/2)&(M-1);
        const int p=i-K;
        if (p>=K+3 && p%4==3 && phi[p]==p-1) values.push_back(w);
    }
    const size_t anchors=values.size();
    std::sort(values.begin(),values.end());
    values.erase(std::unique(values.begin(),values.end()), values.end());
    const size_t R=values.size();
    values.reserve(2*R);
    for (size_t i=0;i<R;++i) values.push_back(values[i]+M);
    U near=0, peak=0;
    size_t end=1;
    for (size_t i=0;i<R;++i) {
        while (values[end]-values[i]<=2*U(K)) ++end;
        near+=end-i-1;
        peak=std::max(peak,U(end-i));
    }
    std::cout<<K<<'\t'<<anchors<<'\t'<<R<<'\t'<<near<<'\t'<<peak<<'\n';
}

int main() {
    std::cout<<"K\tprimes\tdistinct\tnear_pairs\tmax_in_arc\n";
    for (int i=7;i<=23;++i) scan(1<<i);
}
