// Enumerate n<k in [2^j,2^(j+1)) with equal totients on both sides.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using namespace std;

int main() {
    const int hi = 25;
    const int limit = 1 << (hi+1);
    vector<int> phi(limit+1);
    for (int i=0;i<=limit;++i) phi[i]=i;
    for (int p=2;p<=limit;++p)
        if (phi[p]==p)
            for (int k=p;k<=limit;k+=p) phi[k]-=phi[k]/p;
    cout<<"j\tn\tk\tK\n";
    for (int j=10;j<=hi;++j) {
        const int X=1<<j;
        vector<int> head(X), next(X);
        int count=0;
        for (int k=X;k<2*X;++k) {
            uint64_t x=(uint64_t(phi[k-1])<<32)+phi[k+1];
            // A hash limits comparisons. Both exact keys are checked below.
            x^=x>>30;
            x*=0xbf58476d1ce4e5b9ULL;
            x^=x>>27;
            x*=0x94d049bb133111ebULL;
            x^=x>>31;
            int h=int(x & (X-1));
            for (int n=head[h];n;n=next[n-X]) {
                if (phi[n-1]!=phi[k-1] || phi[n+1]!=phi[k+1]
                    || phi[n]==phi[k]) continue;
                // Keep the positions n-2-K,k-2-K legal at all four depths.
                // Search for one prime 3 mod 4 and one even half-totient.
                int witness=0;
                for (int K=(k-2)/3;2*K+8<=n;++K) {
                    int u=n-2-K, v=k-2-K;
                    if (u%4==3 && phi[u]==u-1 && phi[v]%4==0) {
                        witness=K;
                        break;
                    }
                }
                cout<<j<<'\t'<<n<<'\t'<<k<<'\t'<<witness<<'\n';
                ++count;
            }
            next[k-X]=head[h];
            head[h]=k;
        }
        cerr<<j<<' '<<count<<'\n';
    }
}
