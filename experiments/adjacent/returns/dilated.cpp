// Search odd starts in successive disjoint intervals with endpoint ratio 9/8.
// Only count pairs in the same interval. Run without arguments.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <tuple>
#include <vector>
using namespace std;

struct Row {
    uint32_t weighted, central, n, first, second;
    bool operator<(const Row& y) const {
        return tie(weighted,central,n)<tie(y.weighted,y.central,y.n);
    }
};

int main(){
    constexpr uint32_t limit=30000000;
    vector<uint32_t> phi(2*limit+5);
    for(uint32_t i=0;i<phi.size();i++) phi[i]=i;
    for(uint32_t i=2;i<phi.size();i++) if(phi[i]==i)
        for(uint32_t j=i;j<phi.size();j+=i) phi[j]-=phi[j]/i;
    auto label=[&](uint32_t n){
        uint32_t v=0;
        for(uint32_t j=1;j<=32;j++) v+=(phi[n-j]/2)<<(j-1);
        return v;
    };
    int matched=0,nonconstant=0,first=0,second=0,both=0,paired=0;
    cout<<"n\tv\tK\td\tcentral_phi\tbefore\tdoubled_before\tmiddle\n";
    for(uint32_t start=241;start<limit;){
        uint32_t end=min(limit,start*9/8);
        vector<Row> rows;
        for(uint32_t n=start|1;n<end;n+=2)
            rows.push_back({2*phi[n]+phi[n+1],phi[2*n+1],n,label(n),label(2*n)});
        sort(rows.begin(),rows.end());
        for(size_t i=0;i<rows.size();i++) for(size_t j=i+1;j<rows.size();j++){
            const auto &u=rows[i], &w=rows[j];
            if(u.weighted!=w.weighted || u.central!=w.central) break;
            matched++;
            uint32_t n=w.n,v=u.n;
            if(phi[n]==phi[v]) continue;
            nonconstant++;
            if(u.first==w.first || u.second==w.second) return 2;
            int t=__builtin_ctz(phi[n]-phi[v]);
            int x=1+__builtin_ctz(w.first-u.first);
            int y=1+__builtin_ctz(w.second-u.second);
            if(t<x) first++;
            if(t<y) second++;
            if(t>=min(x,y)) continue;
            both++;
            for(uint32_t k=v*5/12;k<v*43/100;k++){
                uint32_t h=v-1-k;
                if(h%4==3 && phi[h]==h-1 && phi[h+n-v]%4==0){
                    cout<<n<<'\t'<<v<<'\t'<<k<<'\t'<<(int(phi[n])-int(phi[v]))/2
                        <<'\t'<<u.central<<'\t'<<x<<'\t'<<y<<'\t'<<t<<'\n';
                    paired++;
                    break;
                }
            }
        }
        start=end;
    }
    cerr<<"matched, nonconstant, first, second, both, paired: "
        <<matched<<" "<<nonconstant<<" "<<first<<" "<<second<<" "<<both<<" "<<paired<<"\n";
    return both!=paired;
}
