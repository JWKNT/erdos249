// c++ -std=c++17 -Wall -Wextra -O3 gap_scan.cpp -o /tmp/gap_scan
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U = uint64_t;

U phi_trial(U n) {
    U out=n;
    for (U p=2; p*p<=n; ++p) if (n%p==0) {
        out-=out/p;
        do { n/=p; } while (n%p==0);
    }
    if (n>1) out-=out/n;
    return out;
}

vector<U> segment(U lo, U len) {
    vector<U> phi(len), rem(len);
    for (U i=0; i<len; ++i) phi[i]=rem[i]=lo+i;
    U limit=sqrt((long double)(lo+len))+1;
    vector<bool> prime(limit+1, true);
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

void scan(U x, U h, U m, const vector<U>& phi) {
    U base=5*x/2, half=U{1}<<(m-1), mask=2*half-1;
    U P=1;
    for (U d:primorial) if (d<10000 && d*d*d<=x) P=d;
    // A start i denotes binary digit i. The endpoint is i+m.
    // Sort by the low m-1 bits, then the last bit, then the start index.
    vector<U> rows;
    rows.reserve(h);
    U word=0;
    constexpr int shift=24;
    assert(h<=(U{1}<<shift) && m+shift<=64);
    for (U u=1; u<h+m; ++u) {
        word=(2*word+phi[u]/2)&mask;
        if (u>=m)
            rows.push_back((((word%half)*2+word/half)<<shift)|(u-m));
    }
    sort(rows.begin(),rows.end());
    U total=0, divisible=0, best=0, g=0, e=0, f=0, K=0;
    const U indexmask=(U{1}<<shift)-1;
    for (size_t a=0,b; a<rows.size(); a=b) {
        b=a+1;
        while (b<rows.size() && rows[b]>>(shift+1)==rows[a]>>(shift+1)) ++b;
        size_t c=a;
        while (c<b && !(rows[c]&(U{1}<<shift))) ++c;
        for (size_t l=a; l<c; ++l) for (size_t r=c; r<b; ++r) {
            U i=rows[l]&indexmask,j=rows[r]&indexmask;
            if (i>j) swap(i,j);
            U gap=j-i, d=1;
            ++total;
            divisible+=(gap%P==0);
            for (U v:primorial) {
                if (gap%v) break;
                d=v;
            }
            if (best<d || (best==d && gap<g)) {
                best=d; g=gap; e=base+i+m; f=base+j+m;
            }
        }
    }
    if (best) {
        for (U k=x; k<=21*x/20; ++k) {
            U p=e-k;
            if (p%4==3 && phi_trial(p)==p-1 && phi_trial(f-k)%4==0) {
                K=k; break;
            }
        }
        assert(K && f<=27*x/10 && e>=24*x/10);
    }
    cout<<x<<'\t'<<m<<'\t'<<h<<'\t'<<P<<'\t'<<total<<'\t'<<divisible
        <<'\t'<<best<<'\t'<<g<<'\t'<<e<<'\t'<<f<<'\t'<<K<<endl;
}

int main() {
    cout<<"X\tm\tH\tP\tpairs\tmatched\tbest_P\tgap\te\tf\tK\n";
    for (int j=11; j<=32; ++j) {
        U x=U{1}<<j, h=pow((long double)x,0.75L);
        long double B=log(log((long double)x));
        U low=ceil(log2(x*log(B)/B)), high=1+ceil(log2(x*B));
        auto phi=segment(5*x/2,h+high);
        scan(x,h,low,phi);
        scan(x,h,high,phi);
    }
}
