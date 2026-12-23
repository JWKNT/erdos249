// Complete enumeration of the four-column unit subfamily n_1,2=b*p_i, n_3,4=c*q_i.
// Usage: ./frames <maximum depth> <maximum multiplier> <frames.tsv> > bands.tsv
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using namespace std;
using u64 = uint64_t;

int main(int argc, char **argv) {
    int N = argc == 4 ? atoi(argv[1]) : 0;
    int C = argc == 4 ? atoi(argv[2]) : 0;
    if (N < 4 || N > 1000000 || C < 1 || C > N) {
        cerr << "usage: ./frames MAX_K MAX_C frames.tsv (4 <= MAX_K <= 1000000)\n";
        return 1;
    }
    ofstream out(argv[3]);
    if (!out) return 1;
    out << "M\tb\tc\ts\te1\te2\te3\te4\tKmin\tKmax\tadmissible\ttranslations\n";
    cout << "M\tKmin\tKmax\tb\tc\tframes\tadmissible\tactive\trepeated\thits\tdepths\tmax\n";
    int maxE = 3*N + 2;
    vector<int> phi(maxE+1);
    for (int i = 0; i <= maxE; ++i) phi[i] = i;
    for (int p = 2; p <= maxE; ++p) if (phi[p] == p)
        for (int i = p; i <= maxE; i += p) phi[i] -= phi[i]/p;
    vector<u64> A(maxE+1);
    for (int i = 3; i <= maxE; ++i) A[i] = 2*A[i-1] + phi[i]/2;
    int L = 4;
    for (u64 M = 16; L <= N; M *= 2) {
        int H = L;
        while (H < N && u64(H+1)*(H+1) < 2*M) ++H;
        int low = 2*L+3, high = 3*H+2, width = high-low+1;
        int bits = 1;
        while ((1 << bits) < 2*width) ++bits;
        vector<int> head(1 << bits), next(width);
        for (int c=1;c<=C && c*c<=2*H+2;++c) for (int b=1;b<=min(2,c);++b) {
            int d=gcd(b,c), period=2*d, step=2*(b/d)*c;
            vector<int> byK(H-L+1,0), fixed;
            for (int r=5;r<=c;++r) if (c%r==0 && phi[r]==r-1) fixed.push_back(r);
            u64 frames=0, admissible=0, active=0, repeated=0, hits=0;
            int best=0;
            auto bucket = [&](u64 diff, int e) {
                u64 key = (diff << 2) | (e & (period-1));
                return (key * 0x9e3779b97f4a7c15ULL) >> (64-bits);
            };
            for (int v=1;2*c*v<=H-1;++v) for (int s : {1,-1}) {
                if (b==c && s==-1) continue;
                int u=phi[c]*v+s;
                if (u<=0) continue;
                int g=2*b*u,h=2*c*v;
                if (g>H-1 || (b==c && g+h+2*b>H-1)) continue;
                fill(head.begin(),head.end(),0);
                for (int e=low; e+g<=high; ++e) {
                    u64 key = bucket((A[e+g]-A[e]) & (M-1),e-b);
                    next[e-low] = head[key];
                    head[key] = e;
                }
                for (int f=low; f+h<=high; ++f) {
                    u64 want = (A[f+h]-A[f]+M/2) & (M-1);
                    for (int e=head[bucket(want,f-c)]; e; e=next[e-low]) {
                        if ((e-b-f+c)%period || ((A[e+g]-A[e])&(M-1))!=want) continue;
                        if (b==c && !(e+g<f || f+h<e)) continue;
                        if (e==f || e+g==f || e==f+h || e+g==f+h) continue;
                        int kl=max(L,max(e+g,f+h)/3),kh=min(H,(min(e,f)-3)/2);
                        if (kh < kl) continue;
                        ++frames;
                        int k0=kl + ((f-c-kl)%(2*c)+2*c)%(2*c);
                        if ((e-b-k0)%(2*b)) k0+=2*c;
                        auto local = [&](int k) {
                            int p=(e-k)/b,q=(f-k)/c;
                            return p%3 && (p+2*u)%3 && q%3 && (q+2*v)%3;
                        };
                        bool ok=false;
                        for (int i=0;i<3;++i) ok=ok||local(k0+i*step);
                        // At odd primes r>=5 dividing c only the p pair is fixed.
                        int p0=(e-k0)/b;
                        for (int r:fixed) if (p0%r==0 || (p0+2*u)%r==0) ok=false;
                        admissible += ok;
                        out << M << '\t' << b << '\t' << c << '\t' << s << '\t' << e << '\t' << e+g
                            << '\t' << f << '\t' << f+h << '\t' << kl << '\t' << kh << '\t' << int(ok) << '\t';
                        int count=0;
                        if (ok) for (int k=k0; k<=kh; k+=step) {
                            int p=(e-k)/b,q=(f-k)/c;
                            if (p<=max(3,c) || q<=max(3,c) || phi[p]!=p-1 || phi[p+2*u]!=p+2*u-1
                                || phi[q]!=q-1 || phi[q+2*v]!=q+2*v-1) continue;
                            if (count) out << ',';
                            out << k;
                            ++count;
                            ++byK[k-L];
                        }
                        out << '\n';
                        best=max(best,count);
                        active += count>0;
                        repeated += count>=2;
                        hits+=count;
                    }
                }
            }
            cout << M << '\t' << L << '\t' << H << '\t' << b << '\t' << c << '\t'
                 << frames << '\t' << admissible << '\t' << active << '\t' << repeated
                 << '\t' << hits << '\t' << count_if(byK.begin(),byK.end(),[](int x){return x>0;})
                 << '\t' << best << endl;
        }
        L=H+1;
    }
    return !out;
}
