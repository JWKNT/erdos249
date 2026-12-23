// clang++ -std=c++17 -O3 scan.cpp -o /tmp/odd_weights && /tmp/odd_weights > scan.tsv
// Keep assertions enabled. Each candidate is accepted or rejected by integer bounds.
#include "../gap_segment.hpp"
#include <algorithm>
#include <cassert>
#include <iomanip>
#include <iostream>

using namespace std;
using Z = __int128;
constexpr Z Q = Z(1) << 54;
constexpr U max_height = U(1) << 42;

struct Result {
    U eligible=0, hits=0, n=0, x=0, y=0;
    int m=0;
    Z residual=0;
    void add(U h, U i, U j, int bit, Z error) {
        ++hits;
        if (!n || h<n || (h==n && min(i,j)<min(x,y))) {
            n=h; x=i; y=j; m=bit; residual=error;
        }
    }
    void show(int j, const char* tag, int cap) const {
        U X=U(1)<<j, K=0;
        if (n) {
            for (K=X; K<=21*X/20; ++K) {
                U u=x-K, v=y-K;
                if (u%4==3 && phi_trial(u)==u-1 && phi_trial(v)%4==0) break;
            }
            assert(K<=21*X/20 && U(m)<=K);
            assert(min(x,y)-K>=K+3 && max(x,y)-K<=2*K+2);
        }
        cout<<j<<'\t'<<tag<<'\t'<<cap<<'\t'<<eligible<<'\t'<<hits<<'\t'<<n<<'\t'
            <<x<<'\t'<<y<<'\t'<<m<<'\t'<<K<<'\t'<<setprecision(12)
            <<double(residual)/double(Q)<<'\t'
            <<ldexp(abs(double(residual))/double(Q)*j,-m)<<'\n';
    }
};

// Scaled lower bounds for the smaller and larger tail are lo and hi.
// The possible midpoints only depend on the low 64 bits of their labels.
void search(int j, U x, U y, Z lo, Z hi, U a, U b, int ceiling,
            bool matched, Result& z) {
    ++z.eligible;
    Z gap=hi-lo;
    assert(gap>2);
    Z C=Q<<ceiling;
    // Any possible n satisfies both strict inequalities
    // n*j*(gap+2)>2*j*hi-C and n*j*(gap-2)<2*j*(hi+2)+C.
    if (matched) assert(Z(max_height)*j*(gap-2)>2*j*(hi+2)+C);
    U stop=matched ? max_height : 255;
    Z first=max<Z>(3,(2*j*hi-C)/(j*(gap+2))+1);
    if (first>stop) return;
    for (U h=U(first)|1; h<=stop && Z(h)*j*(gap-2)<2*j*(hi+2)+C; h+=2) {
        U D=h*a-(h-2)*b; // arithmetic modulo 2^64
        if (!D) continue;
        int bit=__builtin_ctzll(D)+1;
        if (bit>ceiling) continue;
        if (matched) assert(bit==ceiling);
        Z e=2*hi-Z(h)*gap;
        Z mn=(e-2*(Z(h)-2))*j, mx=(e+2*Z(h))*j;
        Z target=Q<<bit;
        if (mn>=target || mx<=-target) continue;
        assert(mn>-target && mx<target);
        z.add(h,x,y,bit,e);
        break; // smallest height for this adjacent pair
    }
}

void run(int j) {
    const int X=1<<j, l=(12*X+4)/5, r=27*X/10;
    const int cap=ceil(3*log(log(double(X))))+3;
    Result matched, unrestricted;
    int maxm=0;
    // Process [start,end) as left endpoints, with one extra endpoint on the right.
    for (int start=l; start<r; start+=1<<19) {
        int end=min(r,start+(1<<19));
        auto phi=segment(start-64,end-start+177);
        vector<U> A(end-start+1);
        U c=0;
        for (int i=start-64; i<=end; ++i) {
            c=2*c+phi[i-start+64]/2;
            if (i>=start) A[i-start]=c;
        }
        Z tail=0; // floor of Q times the tail cut off after index end+112
        for (int i=end+111; i>=start; --i) {
            Z left=(tail+Z(phi[i-start+65]/2)*Q)>>1;
            if (i<end) {
                // Each true scaled tail lies in [lower,lower+2).
                Z lo=min(tail,left), hi=max(tail,left);
                U x=i+(left>tail), y=i+(left<tail);
                U a=A[x-start], b=A[y-start];
                assert(a && b);
                int m=__builtin_ctzll(a)+2;
                assert(m<=60);
                if (((a-b)&((U(1)<<m)-1))==0) {
                    maxm=max(maxm,m);
                    search(j,x,y,lo,hi,a,b,m,true,matched);
                }
                search(j,x,y,lo,hi,a,b,cap,false,unrestricted);
            }
            tail=left;
        }
    }
    assert(unrestricted.eligible==U(r-l));
    matched.show(j,"matched",maxm);
    unrestricted.show(j,"free",cap);
}
int main() {
    cout<<"j\ttype\tmax_m\teligible\thit_pairs\tn\tsmaller_at\tlarger_at\tm\tK\tresidual\tthreshold_fraction\n";
    for (int j=11; j<=25; ++j) run(j);
}
