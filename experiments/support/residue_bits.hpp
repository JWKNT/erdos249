#pragma once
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
