// Exhaust one- and two-column supports, up to simultaneous reversal of signs.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
using U = std::uint64_t;

static U mix(U x) {
    x ^= x >> 30;
    x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x *= UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

int main(int argc, char** argv) {
    const int bits = argc==2 ? std::atoi(argv[1]) : 25;
    if (bits<4 || bits>26) return 2;
    const int X=(1<<bits)-1, limit=3*X+2;
    std::vector<int> a(limit+1);
    for (int i=1;i<=limit;++i) a[i]=i;
    for (int p=2;p<=limit;++p)
        if (a[p]==p)
            for (int i=p;i<=limit;i+=p) a[i]-=a[i]/p;
    for (int& v:a) v/=2;
    std::ofstream hits("hits.tsv"), units("units.tsv");
    if (!hits || !units) return 1;
    hits<<"m\te\tf\tsign_f\tlo\thi\todd_count\tfirst_odd\tpairing\n";
    units<<"K\tm\te\tf\tsign_e\tsign_f\n";
    std::cout<<"m\tlo\thi\tsingle\tminus\tplus\todd_single\todd_minus\todd_plus"
                "\tcovered_K\tunit_count\tlongest_gap\tgap_start\n";
    int lo=4, gap=0, longest=0, gap_start=0;
    U count=0, count_one=0;
    for (int m=4;lo<=X;++m) {
        U mod=U(1)<<m, half=mod/2;
        int hi=lo;
        while (hi<X && U(hi+1)*(hi+1)<2*mod) ++hi;
        int L=2*lo+3,R=3*hi+2, size=R-L+1, slots=1;
        while (slots<3*size/2) slots*=2;
        std::vector<int> index(slots);
        std::vector<U> label(size);
        std::vector<unsigned char> flags(hi-lo+1);
        int patterns[3]={}, un=0;
        auto add=[&](int e,int f,int sign) {
            const int t=sign+1;
            const int left=std::max(lo,(f==0?e:f)/3);
            const int right=std::min(hi,(e-3)/2);
            if (left>right) return;
            patterns[t]++;
            int odd=0, first=0, pairing=0;
            for (int K=left;K<=right;K++) {
                const int g=a[e-K]+(f?sign*a[f-K]:0);
                if (g%2) {
                    ++odd;
                    flags[K-lo]|=1<<t;
                    if (!first) {first=K;pairing=g;}
                    if (g==1 || g==-1) {
                        ++un;
                        units<<K<<'\t'<<m<<'\t'<<e<<'\t'<<f<<'\t'
                             <<g<<'\t'<<sign*g<<'\n';
                    }
                }
            }
            hits<<m<<'\t'<<e<<'\t'<<f<<'\t'<<sign<<'\t'<<left<<'\t'
                <<right<<'\t'<<odd<<'\t'<<first<<'\t'<<pairing<<'\n';
        };
        U w=0;
        for (int f=L-m+1;f<=R;++f) {
            w=(2*w+a[f])&(mod-1);
            if (f<L) continue;
            label[f-L]=w;
            if (w==half) add(f,0,0);
            for (int sign:{-1,1}) {
                U need=(half-sign*w)&(mod-1);
                for (int h=mix(need)&(slots-1);index[h];h=(h+1)&(slots-1))
                    if (label[index[h]-L]==need) add(index[h],f,sign);
            }
            int h=mix(w)&(slots-1);
            while (index[h]) h=(h+1)&(slots-1);
            index[h]=f;
        }
        int hit[3]={}, covered=0, run=0, best=0, start=0;
        for (int k=lo;k<=hi;++k) {
            int mask=flags[k-lo];
            for (int i=0;i<3;i++) hit[i]+=(mask>>i)&1;
            if (mask) {++covered;run=gap=0;}
            else {
                if (++run>best) {best=run;start=k-run+1;}
                if (++gap>longest) {longest=gap;gap_start=k-gap+1;}
            }
        }
        std::cout<<m<<'\t'<<lo<<'\t'<<hi<<'\t'<<patterns[1]<<'\t'
                 <<patterns[0]<<'\t'<<patterns[2]<<'\t'<<hit[1]<<'\t'
                 <<hit[0]<<'\t'<<hit[2]<<'\t'<<covered<<'\t'<<un<<'\t'
                 <<best<<'\t'<<start<<std::endl;
        count+=covered;
        count_one+=hit[1];
        lo=hi+1;
    }
    std::cerr<<"Depths "<<X-3<<", covered "<<count<<", single "<<count_one
             <<", longest gap "<<longest<<" starting at "<<gap_start<<'\n';
}
