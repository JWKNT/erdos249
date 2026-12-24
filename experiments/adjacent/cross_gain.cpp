// Find repeated gains at n=98q-1 and n'=98q'-1, with n,n',q,q' prime.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;

using I = __int128_t;
using Z = int64_t;
constexpr int cap = 20, bits = 72;
const I scale = I(1) << bits;
vector<int> primes;
Z phi(Z n) {
    Z m = n;
    for (int p : primes) {
        if (Z(p)*p > n) break;
        if (n%p == 0) {
            m -= m/p;
            do n /= p; while (n%p == 0);
        }
    }
    return n > 1 ? m-m/n : m;
}
struct Center {
    int q, past;
    I s[2];
    Z n() const { return 98LL*q-1; }
};
struct Best {
    I score = I(1)<<125;
    int a=-1,b=-1,M=0;
};
void printI(ostream& stream, I n) {
    if (n>=10) printI(stream,n/10);
    stream << int(n%10);
}
void report(ostream& stream, int j, int slot, int count, const vector<Center>& v,
            long long pairs, long long under, const Best& best) {
    Z n=v[best.a].n(), m=v[best.b].n(), K=(max(n,m)+3)/3;
    while (true) {
        Z p=n+slot-K, p2=m+slot-K;
        assert(2*K+3<=min(n,m)-1);
        if (p%20==11 && phi(p)==p-1 && phi(p2)%4==0
            && phi(p2+1-2*slot)%4==0) break;
        ++K;
    }
    assert(3*K+2>=max(n,m)+1);
    stream<<j<<'\t'<<slot<<'\t'<<count<<'\t'<<v.size()<<'\t'<<pairs<<'\t'<<under
        <<'\t'<<n<<'\t'<<m<<'\t'<<K<<'\t'<<best.M<<'\t';
    printI(stream,best.score);
    stream<<endl;
}
void scan(int j, const vector<bool>& allowed) {
    const Z X = 1LL<<j;
    vector<Center> v;
    int count=0;
    // Half-open center range [X, 1.2 X).
    for (int q=((int(X/98))/4)*4+3; 5LL*(98LL*q-1)<6LL*X; q+=4) {
        Z n=98LL*q-1;
        if (n<X || !allowed[q]) continue;
        count++;
        int past=0;
        for (int i=cap+1;i>=1;i--) past=(2*past+phi(n-i)/2)&((1<<(cap+1))-1);
        if (past%8) continue;
        assert(phi(n)==n-1 && phi(q)==q-1);
        Z b=21LL*(q-1);
        assert(phi(n+1)/2==b);
        I s=I(b)<<(bits-1);
        for (int l=2;l<=bits;l++) s+=I(phi(n+l)/2)<<(bits-l);
        v.push_back({q,past,{s,2*s-b*scale}});
    }
    for (int slot=0;slot<2;slot++) {
        sort(v.begin(),v.end(),[slot](auto &a,auto &b) {
            return tie(a.s[slot],a.q)<tie(b.s[slot],b.q);
        });
        Best best;
        vector<Best> successes;
        long long pairs=0, under=0;
        for (int M=4;M<=cap;M++) {
            unordered_map<uint64_t,vector<int>> cells;
            for (int i=0;i<int(v.size());i++) {
                auto &a=v[i];
                // Opposite branches impose exactly v2(q-q')=M-1.
                uint64_t key=(uint64_t(a.past&((1<<(M+1))-1))<<M)
                             |(a.q&((1<<M)-1));
                auto it=cells.find(key^(1<<(M-1)));
                if (it!=cells.end()) {
                    pairs+=it->second.size();
                    for (int idx : it->second) {
                        I gap=a.s[slot]-v[idx].s[slot];
                        if (gap+2*X < (scale<<M)) {
                            ++under;
                            successes.push_back({(gap+2*X)<<(cap-M),i,idx,M});
                        }
                        else assert(gap-2*X >= (scale<<M));
                    }
                    int b=it->second.back();
                    I diff=a.s[slot]-v[b].s[slot];
                    // Common tail bound within this scale. Only ordered
                    // adjacent candidates of the opposite branch are needed.
                    I score=(diff+2*X)<<(cap-M);
                    if (score<best.score) best={score,i,b,M};
                }
                cells[key].push_back(i);
            }
        }
        if (!pairs) continue;
        report(cout,j,slot,count,v,pairs,under,best);
        for (const Best& result : successes)
            report(cerr,j,slot,count,v,pairs,under,result);
    }
}
int main() {
    const int limit=102000, Qmax=105200000;
    vector<bool> isprime(limit+1,true),allowed(Qmax+1,true);
    for (int p=2;p<=limit;p++) if (isprime[p]) {
        primes.push_back(p);
        if (Z(p)*p<=limit) for (Z j=Z(p)*p;j<=limit;j+=p) isprime[j]=false;
        for (Z j=Z(p)*p;j<=Qmax;j+=p) allowed[j]=false;
        if (98%p==0) continue;
        int z=1;
        while ((p*z+1)%98) ++z;
        z=(p*z+1)/98;
        for (int j=z;j<=Qmax;j+=p) if (98LL*j-1!=p) allowed[j]=false;
    }
    const char* header="logX\tslot\tprime_hits\tcenters\tpairs\tunder_one\tn\tn2\tK\tM\tupper92";
    cout<<header<<endl;
    cerr<<header<<endl;
    for (int j=20;j<=33;j++) scan(j,allowed);
}
