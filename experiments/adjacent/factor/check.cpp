// Directly enumerate odd weights. Run with scan.tsv as standard input.
#include "../gap_segment.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <string>
#include <tuple>
using namespace std;
using Z=__int128;
constexpr Z Q=Z(1)<<75;
using Winner=tuple<int,int,int,int,int>;

int largest(int n) {
    int r=1;
    for(int i=2;i*i<=n;++i) while(n%i==0) { n/=i; r=i; }
    return max(r,n);
}

int main(){
    string header; getline(cin,header);
    for(int j=11;j<=25;++j){
        int X=1<<j, low=(246LL*X+99)/100, high=251LL*X/100;
        auto phi=segment(low-6,high-low+136);
        auto a=[&](int n){ return Z(phi[n-low+6]/2); };
        array<array<int,7>,7> totals{};
        array<Winner,7> best{};
        for(int p=low;p<=high;++p){
            if(2*a(p)!=p-1) continue;
            int m=__builtin_ctz(p-1), F=1<<m;
            if(m>6 || a(p+1)%F) continue;
            bool ok=true;
            for(int k=1;k<=m;++k) if(a(p-k)%F) ok=false;
            if(!ok) continue;
            int N=int(powl(p,0.61L));
            if(largest(p-1)<=N) continue;
            ++totals[m][0];
            int loose=0, tight=0;
            for(int side:{-1,1}){
                // Directly sum 75 terms, the rest in scaled units is <2^26.
                Z x=0,y=0;
                for(int r=1;r<=75;++r){
                    x=(x<<1)+a(p+r);
                    y=(y<<1)+a(p+side+r);
                }
                Z err=Z(N)<<26;
                assert((y/2-err)*N>a(p)*Q && (y/2-err)*j>Q*F);
                int b=int((x+y/2)/y);
                Z delta=x-b*y, two=2*x;
                int step=int(two/y);
                Z rem=two-step*y;
                for(int A=1;A<N && b<N;A+=2){
                    if(b>0){
                        Z u=delta<0 ? -delta : delta;
                        if((u-err)*N<=a(p)*Q){
                            assert((u+err)*N<a(p)*Q);
                            loose|=side<0 ? 1 : 2;
                        }
                        if((u-err)*j<=F*Q){
                            assert((u+err)*j<F*Q);
                            tight|=side<0 ? 1 : 2;
                            if(gcd(A,b)==1){
                                Winner w{max(A,b),p,side,A,b};
                                if(!get<0>(best[m]) || w<best[m]) best[m]=w;
                            }
                        }
                    }
                    delta+=rem; b+=step;
                    if(2*delta>=y){delta-=y; ++b;}
                }
            }
            if(loose) ++totals[m][loose];
            if(tight) ++totals[m][3+tight];
        }
        for(int m=1;m<=6;++m){
            int jj,mm,count,h,p,side,A,B,K; double err;
            cin>>jj>>mm; assert(jj==j && mm==m);
            for(int actual:totals[m]) {cin>>count; assert(count==actual);}
            cin>>h>>p>>side>>A>>B>>K>>err;
            assert(cin && best[m]==make_tuple(h,p,side,A,B));
        }
    }
    cout<<"All 90 rows agree with direct enumeration.\n";
}
