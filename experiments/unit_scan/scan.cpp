// Exact ternary search at consecutive K. See README.md for proof and usage.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using U = uint64_t;
struct Row { int n, w; array<int,3> a; };
struct Cell { U key, path; };  // path zero means empty
struct Search {
    int K, d, mod, abits, ibits, index_mask, m, p, r, odd, hi;
    vector<Row> rows;
    struct Sum { int w = 0; array<int,3> f = {}; };
    vector<Cell> table;
    vector<int> indices, witness;
    static constexpr size_t max_cells = 1u << 24;   // 256 MiB
    static int bits(int n) { int b=0; for (; n; n>>=1) ++b; return b; }

    Search(int k,int shifts): K(k),d(shifts),mod(0) {
        if (K<4 || K>2048 || d<0 || d>2)
            throw invalid_argument("K must be in [4,2048], 0<=d<=2");
        mod=1<<(bits(K*K)-1);
        vector<int> phi(3*K+3);
        iota(phi.begin(),phi.end(),0);
        for (int i=2;i<(int)phi.size();++i) if (phi[i]==i)
            for (int j=i;j<(int)phi.size();j+=i) phi[j]-=phi[j]/i;
        for (int n=K+3;n<=2*K+2;++n) {
            Row v{}; v.n=n;
            for (int j=0;j<=2;++j) v.a[j]=phi[n+j]/2;
            for (int j=1;j<=K;++j) v.w=(2*v.w+phi[n+j]/2)&(mod-1);
            rows.push_back(v);
        }
        stable_partition(rows.begin(),rows.end(),[](Row const &v){return v.a[0]&1;});
        odd=count_if(rows.begin(),rows.end(),[](Row const &v){return v.a[0]&1;});
        if(d==1) stable_sort(rows.begin(),rows.begin()+odd,[](Row const &a,Row const &b){
            auto score=[](Row const &v){return 5000*((v.w&1)+(v.a[1]&1))+v.a[0]+v.a[1];};
            return score(a)<score(b);
        });
        ibits=bits(K-1)+1; index_mask=(1<<(ibits-1))-1;
    }
    Sum add(Sum x,int i,int s) const {
        x.w+=s*rows[i].w;
        for(int j=0;j<=d;++j) x.f[j]+=s*rows[i].a[j];
        return x;
    }
    U key(Sum x) const {
        U a=U(x.w)&(mod-1), mask=(U(1)<<abits)-1;
        for(int j=0;j<=d;++j) a=(a<<abits)|(U(x.f[j])&mask);
        return a;
    }
    size_t slot(U a) const {
        U h=a;
        h=(h^(h>>30))*0xbf58476d1ce4e5b9ULL;
        h=(h^(h>>27))*0x94d049bb133111ebULL;
        h^=h>>31;
        size_t i=h&(table.size()-1);
        while (table[i].path && table[i].key!=a) i=(i+1)&(table.size()-1);
        return i;
    }
    // Suffix begins at index i, which is at least p>=1. Store the first
    // (largest starting index) suffix of each sum. Its initial sign is +.
    void insert(int start,int depth,Sum sum,U path) {
        if(depth==r) {
            U a=key(sum); Cell &v=table[slot(a)];
            if(!v.path) v={a,path};
            return;
        }
        for(int i=start;i<=K-(r-depth);++i) for(int s:{1,-1})
            insert(i+1,depth+1,add(sum,i,s),path|(U(2*i+(s<0))<<(depth*ibits)));
    }
    bool prefix(int start,int depth,Sum sum) {
        if(start>=odd && !(sum.f[0]&1)) return false; // all remaining F0 terms are even
        if(depth==p) {
            for(int sign:{1,-1}) {
                Sum need{};
                need.w=mod/2-sum.w;
                for(int j=0;j<=d;++j) need.f[j]=(j?0:sign)-sum.f[j];
                U path=table[slot(key(need))].path;
                if(!path || int((path>>1)&index_mask)<start) continue;
                for(int j:indices) witness.push_back(sign*j);
                for(int j=0;j<r;++j,path>>=ibits) {
                    int i=(path>>1)&index_mask;
                    witness.push_back(sign*(path&1?-1:1)*rows[i].n);
                }
                return true;
            }
            return false;
        }
        int end=hi-(p-depth);
        if(depth==0) end=min(end,odd-1); // F0 odd needs an odd column
        // With one odd already present, try the likely all-even continuation first.
        for(int pass=0;pass<2;++pass) {
            int first=pass ? start : max(odd,start);
            int last=pass ? min(odd-1,end) : end;
            for(int i=first;i<=last;++i) for(int s:{1,-1}) {
                indices[depth]=s*rows[i].n;
                if(prefix(i+1,depth+1,add(sum,i,s))) return true;
            }
        }
        return false;
    }
    static U suffix_count(int n,int a) {
        if (a<0 || a>n) return 0;
        U z=1;  // binomial(n,a)*2^a, a<=4 unless K<=16
        for (int j=1;j<=a;++j) z=z*(n-j+1)/j;
        return z<<a;
    }
    bool find(int size) {
        m=size;
        if (m==1) {
            for(auto v:rows) if (v.a[0]==1 && v.w==mod/2 && d==0)
                { witness={v.n}; return true; }
            return false;
        }
        if(!odd || m>K) return false;
        p=(m+1)/2; r=m-p; abits=bits(m*(K+2)+1);
        if (r*ibits>64 || bits(mod-1)+(d+1)*abits>64)
            throw invalid_argument("packed field would exceed 64 bits");
        indices.resize(p);
        // Process manageable bands of first suffix indices. Every split
        // has exactly one band. At a band, the prefix ends before hi.
        int upper=K-r;
        while (upper>=p) {
            hi=upper;
            U count=0;
            // For d=0 at support 4 try a cheap band before filling a large table.
            int floor_index=p;
            if(!d && m==4 && hi==K-r) floor_index=max(p,K-int(3*sqrt(K)));
            while (upper>=floor_index) {
                U add=suffix_count(K-upper-1,r-1);
                if(count+add>max_cells*7/10) break;
                count+=add; --upper;
            }
            if (!count) throw runtime_error("one suffix slice exceeds memory cap");
            size_t cells=8;
            while(cells*7/10<count) cells*=2;
            vector<Cell>().swap(table);
            table.resize(cells);
            for(int i=hi;i>upper;--i)
                insert(i+1,1,add({},i,1),2*i);
            if(prefix(0,0,{})) return true;
        }
        return false;
    }
    void check() const {
        Sum x{}; vector<int> used;
        for (int n:witness) {
            int i=0;
            while(i<K && rows[i].n!=abs(n)) ++i;
            if(i==K || count(used.begin(),used.end(),i)) throw logic_error("bad support");
            used.push_back(i); x=add(x,i,n>0?1:-1);
        }
        if ((int)used.size()!=m || x.f[0]!=1 || (U(x.w)&(mod-1))!=U(mod/2))
            throw logic_error("bad target");
        for(int j=1;j<=d;++j) if(x.f[j]) throw logic_error("bad shift");
    }
};
int main(int argc,char **argv) {
    if(argc!=5) { cerr<<"usage: scan d max_support first_K last_K\n"; return 2; }
    try {
        int d=stoi(argv[1]), limit=stoi(argv[2]), first=stoi(argv[3]), last=stoi(argv[4]);
        if(limit<1 || (limit>10 && (last>16 || limit>16)) || first>last)
            throw invalid_argument("need first_K<=last_K and 1<=max_support<=10 (16 for K<=16)");
        for(int k=first;k<=last;++k) {
            Search s(k,d);
            for(int m=1;m<=min(k,limit);++m) if(s.find(m)) { s.check(); break; }
            cout<<s.K<<" "<<d<<" "<<s.mod<<" ";
            if(s.witness.empty() && limit>=k) cout<<"none";
            else if(s.witness.empty()) cout<<">"<<limit;
            else { cout<<s.witness.size(); for(int v:s.witness) cout<<" "<<v; }
            cout<<'\n';
            if(k%16==0) cout.flush();
        }
    } catch(exception const &e) { cerr<<e.what()<<endl; return 1; }
}
