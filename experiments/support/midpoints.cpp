// For a fixed positive odd entry, which midpoints use at most two even ones?
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using U = std::uint64_t;

struct Test {
    const int K, d, l, N;
    const U all;
    std::vector<int> heads, next, counts;
    std::vector<U> odd, even{0}; // paired sign choices at indices 2i-1, 2i
    Test(int k, const std::vector<int>& a, const std::vector<U>& label, bool prime_only):
        K(k), d(63-__builtin_clzll(U(k)*k)), l(std::min(d,33-__builtin_clz(k))),
        N(1<<l), all((U(1)<<d)-1), heads(N,-1), counts(2*N) {
        for(int n=k+3;n<=2*k+2;++n) {
            U w=label[k+n];
            if (a[n]&1) {
                if(!prime_only || ((n&3)==3 && a[n]==(n-1)/2)) odd.push_back(w);
            }
            else { even.push_back(w);even.push_back(-w); }
        }
        for(int i=0;i<int(even.size());++i) {
            int r=even[i]&(N-1);
            next.push_back(heads[r]);
            heads[r]=i;
            ++counts[N+r];
        }
        for(int m=N/2;m;m/=2)
            for(int i=0;i<m;++i) counts[m+i]=counts[2*m+i]+counts[3*m+i];
    }
    // Try x + even[j] + even[i], never repeating a nonzero position.
    void add(U& seen, U x, int j) const {
        U y=x+even[j];
        if ((seen & all) != all && (seen>>l)!=(all>>l)) {
            for(int i=heads[(-y)&(N-1)];i>=0;i=next[i]) {
                if(j && (j+1)/2==(i+1)/2) continue;
                U w=y+even[i];
                seen|=(w&-w)&all;
            }
        }
        U missing=(~seen)&(N-1);
        while (missing) {
            U bit=missing&-missing;
            int size=2*bit, mask=size-1;
            int r=(bit-y)&mask;
            int ways=counts[size+r];
            if(j) {
                ways-=int(even[j]&mask)==r;
                ways-=int((-even[j])&mask)==r;
            }
            if(ways) seen|=bit;
            missing-=bit;
        }
    }
    void run() const {
        U pairs=0, triples=0;
        int prefix=0, first_shared=0;
        for(int h=0;h<int(odd.size());++h) {
            U x=odd[h];
            add(pairs,x,0);
            if(first_shared) continue;
            U seen=0;
            for(int j=0;j<int(even.size()) && seen!=all;++j) add(seen,x,j);
            triples|=seen;
            if(!prefix && triples==all) prefix=h+1;
            if(seen==all) first_shared=h+1;
        }
        std::cout<<K<<'\t'<<d<<'\t'<<odd.size()<<'\t'<<(all^pairs)
                 <<'\t'<<(all^triples)<<'\t'<<prefix<<'\t'<<first_shared<<'\n';
    }
};

int main(int argc,char** argv) {
    int X=argc>1?std::stoi(argv[1]):8192;
    if(X<4||X>131072) return 2;
    std::vector<int> a(3*X+3);
    std::iota(a.begin(),a.end(),0);
    for(int p=2;p<=3*X+2;++p) if(a[p]==p)
        for(int n=p;n<=3*X+2;n+=p) a[n]-=a[n]/p;
    std::vector<U> label(a.size());
    for(int n=3;n<=3*X+2;++n) {
        a[n]/=2;
        label[n]=2*label[n-1]+a[n];
    }
    std::cout<<"K\td\todd\tmissing2\tmissing3\tprefix\tshared\n";
    bool prime_only=argc>2 && std::string(argv[2])=="prime";
    for(int k=4;k<=X;++k) Test(k,a,label,prime_only).run();
}
