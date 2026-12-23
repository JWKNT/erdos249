// Run with assertions enabled. See README.md.
#include "../gap_segment.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <iomanip>
#include <iostream>
#include <numeric>
using namespace std;
using Z = __int128;
constexpr Z Q = Z(1)<<54;

struct Best {
    U count=0, t=0, A=0, B=0;
    Z error=0;
    void check(U n, U j, U m, Z x, Z y) {
        ++count;
        const U F=U(1)<<m, cap=U(2)<< (j-m); // X/E
        const Z goal=Q*F;
        assert(j*x>goal+4*j*cap && j*y>2*goal+8*j*cap);
        // The closest integer to a*x/y is the only possible B.
        // Track its quotient and signed remainder with additions.
        Z r=x+y/2;
        U b=U(r/y);
        r-=b*y;
        const Z step=2*x;
        const U advance=U(step/y);
        const Z rest=step-advance*y;
        for(U a=1; a<=cap && b<=cap && (!A || max(a,b)<max(A,B)); a+=2) {
            Z err=r-y/2;
            if (b && (err-2*b)*j<goal && (err+2*a)*j>-goal) {
                assert((err+2*a)*j<goal && (err-2*b)*j>-goal);
                if(gcd(a,b)==1) {
                    A=a; B=b; t=n; error=err;
                    break;
                }
            }
            r+=rest; b+=advance;
            if(r>=y) {r-=y; ++b;}
        }
    }
    void show(U j,U m,const char* sample) const {
        U X=U(1)<<j,K=0;
        if(t) {
            for(K=X; K<=21*X/20; ++K) {
                U u=t-K;
                if(u%4==3 && phi_trial(u)==u-1 && phi_trial(u-1)%4==0) break;
            }
            assert(K<=21*X/20 && t-1-K>=K+3 && t-K<=2*K+2);
        }
        cout<<sample<<'\t'<<j<<'\t'<<m<<'\t'<<count<<'\t'<<max(A,B)<<'\t'<<A<<'\t'<<B
            <<'\t'<<t<<'\t'<<K<<'\t'<<setprecision(12)<<double(error)/double(Q)<<'\n';
    }
};

void run(U j) {
    U X=U(1)<<j, l=(246*X+99)/100, r=251*X/100;
    array<Best,7> strict{}, label{};
    vector<bool> prime(r/2+1,true);
    prime[0]=prime[1]=false;
    for(U d=2;d*d<=r/2;++d) if(prime[d])
        for(U i=d*d;i<=r/2;i+=d) prime[i]=false;
    for(U start=l;start<=r;start+=1<<18) {
        U stop=min(r+1,start+(1<<18));
        auto phi=segment(start-8,stop-start+8+112);
        auto a=[&](U n) {return phi[n-start+8]/2;};
        Z x=0;
        for(U n=stop+112; n-->start;) {
            Z y=(x+Q*a(n))/2;
            if(n<stop && !(n&1)) {
                U m=__builtin_ctzll(n);
                U p=n>>m, F=U(1)<<m;
                if(m<=6 && p%8==3 && prime[p]) {
                    bool ok=true;
                    for(U d=3;d*d*d*d*d<=X;d+=2) if(((p-1)/2)%d==0) ok=false;
                    U residue=0;
                    for(U k=m;k>0;--k) residue=2*residue+a(n-k);
                    if(ok && residue%F==0) label[m].check(n,j,m,x,y);
                    for(U k=1;k<=m;++k) if(a(n-k)%F) ok=false;
                    if(ok) {
                        assert(a(n)==(F/2)*((p-1)/2));
                        strict[m].check(n,j,m,x,y);
                    }
                }
            }
            x=y;
        }
    }
    for(U m=1;m<=6;++m) {strict[m].show(j,m,"block"); label[m].show(j,m,"label");}
}

int main(){
    cout<<"sample\tj\tm\teligible\theight\tA\tB\tt\tK\terror\n";
    for(U j=11;j<=25;++j) run(j);
}
