// Exactly one prime 3 mod 4 and two distinct even positions, fixed signs.
#include "residue_bits.hpp"

void scan(int l) {
    const int K=1<<l, m=2*l;
    const U M=U(1)<<m;
    std::vector<int> phi(3*K+3);
    std::iota(phi.begin(),phi.end(),0);
    for (int p=2;p<=3*K+2;++p) if (phi[p]==p)
        for (int n=p;n<=3*K+2;n+=p) phi[n]-=phi[n]/p;
    std::vector<U> even, prime;
    U w=0;
    for (int i=2*K+4-m;i<=3*K+2;++i) {
        w=(2*w+phi[i]/2)&(M-1);
        const int n=i-K;
        if (n<K+3) continue;
        if (phi[n]%4==0) even.push_back(w);
        if (n%4==3 && phi[n]==n-1) prime.push_back(w);
    }
    Bits base(m);
    for (size_t i=0;i<even.size();++i)
        for (size_t j=0;j<i;++j) base.put(even[i]+even[j]);
    for (int sign:{1,-1}) {
        Bits found(m);
        for (U x:prime) for (U y:even) found.put(x+sign*y);
        U two=found.count();
        std::fill(found.w.begin(),found.w.end(),0);
        size_t anchors=0;
        U covered=0;
        // Count sign*prime + even + even. Negation preserves coverage.
        for (U x:prime) {
            found.include(base,sign*x);
            ++anchors;
            covered=found.count();
            if (covered==M) break;
        }
        std::cout<<K<<'\t'<<m<<'\t'<<prime.size()<<'\t'<<even.size()
                 <<'\t'<<(sign>0?"plus":"minus")<<'\t'<<two
                 <<'\t'<<covered<<'\t'<<anchors<<'\t'
                 <<found.full_bits(m)<<std::endl;
    }
}

int main(int argc,char** argv) {
    int lo=argc>=2?std::stoi(argv[1]):4, hi=argc>=3?std::stoi(argv[2]):15;
    if (lo<4 || hi>15 || lo>hi) return 2;
    std::cout<<"K\tm\tprimes\teven\tsign\ttwo\tthree\ttried\tfull_bits\n";
    for (int i=lo;i<=hi;++i) scan(i);
}
