// c++ -std=c++17 -O3 -march=native -Wall -Wextra scan.cpp -o scan
// ./scan 17 > bands.tsv && python3 -B audit.py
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
using Triple = std::array<int,3>;

int main(int argc,char **argv) {
    const int bits=argc==2 ? std::atoi(argv[1]) : 17;
    if (bits<4 || bits>25) return 2;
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
    hits<<"m\te\tf\tg\ta\tb\tk\tl\ts\tfirst_K\tlast_K\tstep\tunits\tfirst_unit\n";
    units<<"K\tm\te\tf\tg\tk\tl\ts\tv\tu\tp\tF1\n";
    std::cout<<"m\tlo\thi\tpatterns\tendpoints\tactive_patterns\tactive_endpoints"
                "\tunits_plus\tunits_minus\tcovered_plus\tcovered_minus\tcovered_K"
                "\tduplicate_supports\tzero_F1\n";
    U nhit=0, nep=0, nactive=0, nae=0, total=0, covered=0, duplicates=0, zeros=0;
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
        std::set<Triple> endpoints, active_endpoints;
        int patterns=0, active=0, count[2]={}, dup=0, zero=0;
        auto hit=[&](int e,int a,int k,int l,int s) {
            int x=1<<k, y=1<<l, b=x+y+2*s-1;
            int f=e+2*a, g=e+a-b, type=s==1?0:1;
            if (g<L || g>=f || g==e) return;
            if (((label[e]+label[f]-label[g])&(mod-1))!=half) return;
            int left=std::max(lo,f/3);
            int right=std::min(hi,(std::min(e,g)-3)/2);
            // The stronger oddness congruence determines K modulo step.
            int step=4*std::max(x,y), residue=k>=l?e-2*x:f-2*y;
            left+=int(S(residue-left)&S(step-1));
            if (left>right) return;
            right-=(right-left)%step;
            if ((e-left)%(4*x)!=2*x || (f-left)%(4*y)!=2*y ||
                (g-left)%2!=1) std::abort();
            ++patterns;
            endpoints.insert({e,f,g});
            int first=0, number=0;
            for (int K=left;K<=right;K+=step) {
                int v=(e-K)/(2*x), u=(f-K)/(2*y), p=g-K;
                if (!prime[v] || !prime[u] || !prime[p]) continue;
                if (!seen.insert({K,e,f,g}).second) { ++dup; continue; }
                if (p!=x*v+y*u-b || s*(phi[e-K]+phi[f-K]-phi[p])!=1 ||
                    std::min(e,g)<2*K+3 || f>3*K+2) std::abort();
                const int F1=s*(phi[e-K+1]+phi[f-K+1]-phi[p+1]);
                if (F1==0) ++zero;
                units<<K<<'\t'<<m<<'\t'<<e<<'\t'<<f<<'\t'<<g<<'\t'<<k
                     <<'\t'<<l<<'\t'<<s<<'\t'<<v<<'\t'<<u<<'\t'<<p<<'\t'<<F1<<'\n';
                flags[K-lo]|=1<<type;
                if (first==0) first=K;
                ++number;
            }
            count[type]+=number;
            if (number) {++active;active_endpoints.insert({e,f,g});}
            hits<<m<<'\t'<<e<<'\t'<<f<<'\t'<<g<<'\t'<<a<<'\t'<<b<<'\t'<<k
                <<'\t'<<l<<'\t'<<s<<'\t'<<left<<'\t'<<right<<'\t'<<step
                <<'\t'<<number<<'\t'<<first<<'\n';
        };
        // v,u >=3 implies 6*max(x,y)<=2*hi+2. Legal e satisfies
        // 3(e-3)>=2(e+2a-2), whence e>=4a+5. f largest in both signs.
        for (int a=1;4*a+5<=R-2*a;a++) {
            const int start=std::max(L,4*a+5), stop=R-2*a;
            if (stop<start) continue;
            auto check=[&](int k,int l) {
                // k<=l; both orderings and signs share the same prefilter.
                int b=(1<<k)+(1<<l)+1;
                const S *x=low.data()+start, *y=x+2*a, *z=x+(a-b);
                const int size=stop-start+1;
                for (int block=0;block<size;block+=128) {
                    int top=std::min(block+128,size);
                    S any=0;
                    for (int i=block;i<top;i++) {
                        S t=x[i]+y[i]-target;
                        any|=S(t==z[i])|S(t==z[i+4]);
                    }
                    if (any) for (int i=block;i<top;i++) {
                        S t=x[i]+y[i]-target;
                        for (int s:{1,-1}) if (t==z[i+(s==1?0:4)]) {
                            hit(i+start,a,k,l,s);
                            if (k<l) hit(i+start,a,l,k,s);
                        }
                    }
                }
            };
            int t=__builtin_ctz(unsigned(a));
            // Equal valuations force 2^(k+1)|a; unequal force min(k,l)=v2(a).
            for (int l=0;6*(1<<l)<=2*hi+2;l++) {
                if (l<t) check(l,l);
                else if (l>t) check(t,l);
            }
        }
        int c[2]={}, both=0;
        for (int x:flags) {c[0]+=(x&1);c[1]+=(x>>1);both+=(x!=0);}
        std::cout<<m<<'\t'<<lo<<'\t'<<hi<<'\t'<<patterns<<'\t'<<endpoints.size()
                 <<'\t'<<active<<'\t'<<active_endpoints.size()<<'\t'<<count[0]<<'\t'<<count[1]
                 <<'\t'<<c[0]<<'\t'<<c[1]<<'\t'<<both<<'\t'<<dup<<'\t'<<zero<<std::endl;
        nhit+=patterns; nep+=endpoints.size(); nactive+=active; nae+=active_endpoints.size();
        total+=count[0]+count[1];covered+=both;duplicates+=dup;zeros+=zero;
        lo=hi+1;
    }
    std::cerr<<"Depths "<<X-3<<", patterns "<<nhit<<", endpoint triples "<<nep
             <<", active "<<nactive<<" on "<<nae<<" endpoints, units "<<total
             <<", covered "<<covered<<", duplicates "<<duplicates<<", F1=0 "<<zeros<<'\n';
    return hits && units && std::cout ? 0 : 1;
}
