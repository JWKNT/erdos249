// c++ -std=c++17 -O3 -march=native -Wall -Wextra scan.cpp -o scan
// ./scan 19 > bands.tsv   # also writes hits.tsv and units.tsv
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <vector>
using U = std::uint64_t;
using S = std::uint32_t;

int main(int argc,char **argv) {
    const int bits=argc==2 ? std::atoi(argv[1]) : 18;
    if (bits<4 || bits>26) return 2;
    const int X=(1<<bits)-1, end=3*X+2;
    std::vector<int> phi(end+1);
    std::vector<unsigned char> prime(end+1);
    for (int i=1;i<=end;i++) phi[i]=i;
    for (int p=2;p<=end;p++) if (phi[p]==p) {
        prime[p]=1;
        for (int i=p;i<=end;i+=p) phi[i]-=phi[i]/p;
    }
    for (int &x:phi) x/=2;
    std::ofstream hits("hits.tsv"), units("units.tsv");
    if (!hits || !units) return 1;
    hits<<"m\te\ta\tb\tf\tg\tfirst_K\tlast_K\tunits\tfirst_unit\n";
    units<<"K\tm\tv\ta\tb\tw\tn1\tn2\tn3\ts1\ts2\ts3\tF1\n";
    std::cout<<"m\tlo\thi\thits_3\thits_neg1\tactive_3\tactive_neg1"
                "\tunits_3\tunits_neg1\tcovered_3\tcovered_neg1\tcovered_K"
                "\tduplicate_supports\tzero_F1\n";
    U nhit=0, nactive=0, total=0, covered=0, duplicates=0, zeros=0;
    int lo=4;
    for (int m=4;lo<=X;m++) {
        const U mod=U(1)<<m, half=mod/2;
        int hi=lo;
        while (hi<X && U(hi+1)*(hi+1)<2*mod) hi++;
        const int L=2*lo+3, R=3*hi+2;
        std::vector<U> label(R+1);
        std::vector<S> low(R+1);
        // Scaling turns equality mod 2^m into uint32_t equality for m<=32.
        const int sh=std::max(0,32-m);
        const S target=S(half<<sh);
        U cur=0;
        for (int i=L-m+1;i<=R;i++) {
            cur=(2*cur+phi[i])&(mod-1);
            label[i]=cur;
            low[i]=S(cur<<sh);
        }
        std::vector<unsigned char> flags(hi-lo+1);
        std::set<std::array<int,4>> seen;
        int patterns[2]={}, active[2]={}, count[2]={}, dup=0, zero=0;
        auto hit=[&](int e,int a,int b) {
            const int f=e+2*a, g=e+a-b, type=b==3?0:1;
            if (g<L || g>R || g==e || g==f) return;
            if (((label[e]+label[f]-label[g])&(mod-1))!=half) return;
            // f largest for all a>=2. g can precede e when (a,b)=(2,3).
            int left=std::max(lo,f/3);
            int right=std::min(hi,(std::min(e,g)-3)/2);
            // n1=e-K=2v for an odd prime v. K advances by four.
            left+=(e-2-left)&3;
            if (left>right) return;
            right-= (right-left)&3;
            patterns[type]++;
            int first=0, number=0;
            for (int K=left;K<=right;K+=4) {
                int v=(e-K)/2, w=g-K;
                if (!prime[v] || !prime[v+a] || !prime[w]) continue;
                if (!seen.insert({K,e,f,g}).second) { ++dup; continue; }
                const int sign=type==0?1:-1;
                int n=e-K, l=f-K;
                if (n!=2*v || l!=2*(v+a) || w!=2*v+a-b ||
                    sign*(phi[n]+phi[l]-phi[w])!=1 ||
                    std::min(n,w)<K+3 || l>2*K+2) std::abort();
                const int F1=sign*(phi[n+1]+phi[l+1]-phi[w+1]);
                if (F1==0) ++zero;
                units<<K<<'\t'<<m<<'\t'<<v<<'\t'<<a<<'\t'<<b<<'\t'<<w
                     <<'\t'<<n<<'\t'<<l<<'\t'<<w<<'\t'<<sign<<'\t'<<sign
                     <<'\t'<<-sign<<'\t'<<F1<<'\n';
                flags[K-lo]|=1<<type;
                if (first==0) first=K;
                ++number;
            }
            count[type]+=number;
            active[type]+=(number>0);
            hits<<m<<'\t'<<e<<'\t'<<a<<'\t'<<b<<'\t'<<f<<'\t'<<g
                <<'\t'<<left<<'\t'<<right<<'\t'<<number<<'\t'<<first<<'\n';
        };
        // v>=5 so both v and v+a are odd. Legal e satisfies
        // 3(e-3)>=2(e+2a-2), whence e>=4a+5. Check exact bounds on hits.
        for (int a=2;4*a+5<=R-2*a;a+=2) {
            const int start=std::max(L,4*a+5), stop=R-2*a;
            const S *x=low.data(), *y=x+2*a, *z=x+(a-3+L);
            // Blocks give a branch-free vectorizable prefilter.
            for (int k=start;k<=stop;k+=128) {
                int top=std::min(k+128,stop+1);
                S any=0;
                for (int i=k;i<top;i++) {
                    S s=x[i]+y[i]-target;
                    any|=S(s==z[i-L])|S(s==z[i-L+4]);
                }
                if (any) for (int i=k;i<top;i++) {
                    S s=x[i]+y[i]-target;
                    if (s==z[i-L]) hit(i,a,3);
                    if (s==z[i-L+4]) hit(i,a,-1);
                }
            }
        }
        int c[2]={}, both=0;
        for (int x:flags) {c[0]+=(x&1);c[1]+=(x>>1);both+=(x!=0);}
        std::cout<<m<<'\t'<<lo<<'\t'<<hi<<'\t'<<patterns[0]<<'\t'<<patterns[1]
                 <<'\t'<<active[0]<<'\t'<<active[1]<<'\t'<<count[0]<<'\t'<<count[1]
                 <<'\t'<<c[0]<<'\t'<<c[1]<<'\t'<<both<<'\t'<<dup<<'\t'<<zero<<std::endl;
        nhit+=patterns[0]+patterns[1]; nactive+=active[0]+active[1];
        total+=count[0]+count[1];covered+=both;duplicates+=dup;zeros+=zero;
        lo=hi+1;
    }
    std::cerr<<"Depths "<<X-3<<", hits "<<nhit<<", active "<<nactive
             <<", units "<<total<<", coverage "<<covered<<", duplicates "
             <<duplicates<<", F1=0 "<<zeros<<'\n';
    return hits && units && std::cout ? 0 : 1;
}
