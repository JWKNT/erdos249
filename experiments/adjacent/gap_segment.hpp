#pragma once
#include <cmath>
#include <cstdint>
#include <vector>

using U = std::uint64_t;

inline U phi_trial(U n) {
    U out=n;
    for (U p=2; p*p<=n; ++p) if (n%p==0) {
        out-=out/p;
        do { n/=p; } while (n%p==0);
    }
    if (n>1) out-=out/n;
    return out;
}

inline std::vector<U> segment(U lo, U len) {
    std::vector<U> phi(len), rem(len);
    for (U i=0; i<len; ++i) phi[i]=rem[i]=lo+i;
    U limit=std::sqrt((long double)(lo+len))+1;
    std::vector<bool> prime(limit+1, true);
    for (U p=2; p<=limit; ++p) if (prime[p]) {
        for (U t=p*p; t<=limit; t+=p) prime[t]=false;
        for (U i=(p-lo%p)%p; i<len; i+=p) {
            phi[i]-=phi[i]/p;
            do { rem[i]/=p; } while (rem[i]%p==0);
        }
    }
    for (U i=0; i<len; ++i) if (rem[i]>1) phi[i]-=phi[i]/rem[i];
    return phi;
}

constexpr U primorial[] = {1,2,6,30,210,2310,30030,510510,9699690,223092870};
