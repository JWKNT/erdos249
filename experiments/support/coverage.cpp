// Signed coverage at dyadic depths. See coverage.md for definitions.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using U = std::uint64_t;

struct Bits {
    U mask;
    std::vector<U> w;
    explicit Bits(int m): mask((U(1)<<m)-1), w((mask+1)/64) {}
    void put(U x) {
        x &= mask;
        w[x>>6] |= U(1)<<(x&63);
    }
    U count() const {
        U s=0;
        for (auto x:w) s+=__builtin_popcountll(x);
        return s;
    }
    // Add x to every marked residue of source and include the results.
    void include(const Bits& source, U x) {
        U j=((-x)&mask)>>6, t=(-x)&63, wrap=w.size()-1;
        for (U& v:w) {
            v |= source.w[j]>>t;
            j=(j+1)&wrap;
            if(t) v |= source.w[j]<<(64-t);
        }
    }
    // Largest dyadic quotient covered. Destroys the input bitmap.
    int full_bits(int m) {
        while (m>6 && count()!=mask+1) {
            size_t half=w.size()/2;
            for(size_t j=0;j<half;++j) w[j]|=w[j+half];
            w.resize(half);
            mask>>=1;
            --m;
        }
        if (m>6) return m;
        U x=w[0];
        for (;m>0;--m) {
            int k=1<<m;
            U all=~U(0)>>(64-k);
            if ((x&all)==all) return m;
            x|=x>>(k/2);
        }
        return (x&1)?0:-1;
    }
};

void scan(int l, bool small) {
    int K=1<<l, m=small ? (3*l)/2 : 2*l;
    std::vector<int> a(3*K+3);
    std::iota(a.begin(),a.end(),0);
    for(int p=2;p<=3*K+2;++p) if (a[p]==p)
        for(int j=p;j<=3*K+2;j+=p) a[j]-=a[j]/p;
    std::vector<U> even,odd;
    U W=0, M=U(1)<<m;
    for (int i=2*K+4-m;i<=3*K+2;++i) {
        W=(2*W+a[i]/2)&(M-1);
        if(i>=2*K+3) ((a[i-K]/2)&1 ? odd : even).push_back(W);
    }
    Bits found(m);
    for(U x:odd) {found.put(x);found.put(-x);}
    U single=found.count();
    for(U x:odd) for(U y:even) {
        found.put(x+y);found.put(-x-y);
        found.put(x-y);found.put(y-x);
    }
    U pairs=found.count();
    int m2=found.full_bits(m);
    found=Bits(m);
    Bits base(m);
    base.put(0);
    for(U x:even) {base.put(x);base.put(-x);}
    // At lower precision, stop if already full.
    for (size_t j=0;j<even.size();++j) {
        U x=even[j];
        for (size_t i=0;i<j;++i) {
            U y=even[i];
            base.put(x+y);base.put(-x-y);
            base.put(x-y);base.put(y-x);
        }
        if (small && j>0 && !(j&(j-1)) && base.count()==M) break;
    }
    U reached=0;
    size_t anchors=0;
    for(U x:odd) {
        found.include(base,x);
        found.include(base,-x);
        ++anchors;
        reached=found.count();
        if (reached==M) break;
    }
    int fixed=base.full_bits(m);
    std::cout<<K<<'\t'<<m<<'\t'<<odd.size()<<'\t'<<single<<'\t'
             <<pairs<<'\t'<<m2<<'\t'<<reached<<'\t'<<anchors<<'\t'<<fixed<<std::endl;
}

int main(int argc,char** argv) {
    int lo=argc>=2 ? std::stoi(argv[1]) : 5;
    int hi=argc>=3 ? std::stoi(argv[2]) : 14;
    bool small=argc>=4 && std::string(argv[3])=="short";
    if(lo<4 || hi<lo || hi>(small?17:15)) return 2;
    std::cout<<"K\tm\todd\tsingle\tat_most_2\tpair_bits\tat_most_3\todd_prefix\tfixed_bits\n";
    for(int l=lo;l<=hi;++l) scan(l,small);
}
