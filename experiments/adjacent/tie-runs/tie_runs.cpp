// clang++ -std=c++20 -O3 -Wall -Wextra tie_runs.cpp -o tie_runs
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;

using U=unsigned __int128;
using S=__int128;
constexpr int bits=48;
constexpr int prec=48;
constexpr int maxrun=24;
struct OddTotients {
    vector<unsigned> table;
    explicit OddTotients(){}
    void init(unsigned lim){
        table.resize((lim+1)/2);
        for(unsigned i=1;i<lim;i+=2)table[i/2]=i;
        for(unsigned p=3;p<lim;p+=2)if(table[p/2]==p)
            for(unsigned n=p;n<lim;n+=2*p)table[n/2]-=table[n/2]/p;
    }
    unsigned operator[](unsigned n) const {
        int k=countr_zero(n);
        return table[(n>>k)/2]<<max(k-1,0);
    }
} phi;
bool expanded=false;
struct Point { uint64_t pre; unsigned n,val; };
struct Best {
    U value=~U(0);
    unsigned n=0,v=0,k=0,mg=0;
    array<unsigned,maxrun+2> M{};
    void set(U val,unsigned nn,unsigned vv,unsigned kk,unsigned mm,const auto& levels){
        value=val;n=nn;v=vv;k=kk;mg=mm;M=levels;
    }
};
struct Cell {
    int64_t count=0, half=0, tiny=0,tinymax=0;
    Best terminal,peak,whole;
    void push(unsigned n,unsigned v,unsigned m,const auto& levels,int r,U tail,U maxerr,U all){
        ++count;half+=tail<(U(1)<<(bits+prec));tiny+=tail<(U(1)<<(bits+prec-3));tinymax+=maxerr<(U(1)<<(bits+prec-3));
        if(tail>=terminal.value&&maxerr>=peak.value&&all>=whole.value)return;
        for(unsigned k=(v+1)/3;2*k+unsigned(r)+5<=n;++k) {
            if(phi[n-1-k]%4==2 && phi[v-1-k]%4==0) {
                if(tail<terminal.value)terminal.set(tail,n,v,k,m,levels);
                if(maxerr<peak.value)peak.set(maxerr,n,v,k,m,levels);
                if(all<whole.value)whole.set(all,n,v,k,m,levels);
                break;
            }
        }
    }
};
void out(U v){ if(v>9)out(v/10);cout<<char(48+v%10); }
U score(unsigned n,unsigned v,int r,unsigned M) {
    S d=0;
    for(int j=1;j<=prec;++j)d=2*d+int(phi[n+r+j]/2)-int(phi[v+r+j]/2);
    if(d<0)d=-d;
    return (U(2*d)+v+r+prec+2)<<(bits-M);
}
void scan(int j) {
    vector<Point> pts;
    const unsigned lo=1u<<(j-1),hi=1u<<j;
    pts.reserve((hi-lo)/(j/2));
    uint64_t pre=0;
    unsigned start0=expanded ? max(128u,2*lo/3) : lo;
    for(unsigned n=start0-64;n<hi;++n){
        if(n>=start0&&phi[n-1]==n-2)pts.push_back({pre,n,phi[n]});
        pre=2*pre+phi[n]/2;
    }
    sort(pts.begin(),pts.end(),[](const Point& a,const Point& b) {return tie(a.val,a.n)<tie(b.val,b.n);});
    Cell rows[2][maxrun+1]{};
    int64_t pairs=0,large=0;
    for(size_t i=0;i<pts.size();++i) {
        const Point& p=pts[i];
        for(size_t l=i+1;l<pts.size()&&p.val==pts[l].val;++l) {
            const Point& q=pts[l];
            unsigned n=p.n,v=q.n;
            if(expanded){
                if(v<lo)continue;
                if(2u*((v+1)/3)+7>n)break;
            }else if(5ull*v>7ull*n)break;
            ++pairs;
            uint64_t d=2*(p.pre-q.pre);
            unsigned t=1+unsigned(countr_zero(d));
            if(t>bits){++large;continue;}
            uint64_t e=2*d+phi[n+1]/2-phi[v+1]/2;
            unsigned s=1+unsigned(countr_zero(e));
            if(s<=t+1)continue;
            if(s>bits){++large;continue;}
            e=2*e+phi[n+2]/2-phi[v+2]/2;
            unsigned w=1+unsigned(countr_zero(e));
            if(w<=s+1)continue;
            if(w>bits){++large;continue;}
            unsigned m=countr_zero(v-n);
            bool clean=m<=16&&((p.pre-(n-2)/2)%(uint64_t(2)<<m)==0)&&((q.pre-(v-2)/2)%(uint64_t(2)<<m)==0);
            array<unsigned,maxrun+2> M{};M[0]=t-1;M[1]=t;M[2]=s;M[3]=w;
            U start=score(n,v,0,t),peak=score(n,v,1,s);
            for(int r=2;r<=maxrun;++r){
                if(2u*((v+1)/3)+5+r>n)break;
                if(r>2) {
                    e=2*e+phi[n+r]/2-phi[v+r]/2;
                    M[r+1]=1+unsigned(countr_zero(e));
                    if(M[r+1]<=M[r]+1)break;
                    if(M[r+1]>bits){++large;break;}
                }
                U tail=score(n,v,r,M[r+1]);
                peak=max(peak,tail);
                rows[0][r].push(n,v,m,M,r,tail,peak,max(peak,start));
                if(clean)rows[1][r].push(n,v,m,M,r,tail,peak,max(peak,start));
            }
        }
    }
    for(int i=0;i<2;i++)for(int r=2;r<=maxrun;r++){
        const auto& c=rows[i][r];
        if(c.count==0)continue;
        for(int k=0;k<3;k++){
            const auto& s=k==0?c.terminal:k==1?c.peak:c.whole;
            cout<<j<<'\t'<<i<<'\t'<<r<<'\t'<<k<<'\t'<<c.count<<'\t'<<c.half<<'\t'<<c.tiny<<'\t'<<c.tinymax<<'\t'<<s.n<<'\t'<<s.v<<'\t'<<s.k<<'\t'<<s.mg<<'\t';
            for(int j0=0;j0<=r+1;j0++)cout<<(j0?",":"")<<s.M[j0];
            cout<<'\t';out(s.value);cout<<'\n';
        }
    }
    cerr<<j<<" pairs="<<pairs<<" large="<<large<<'\n';
    cout.flush();
}
int main(int argc,char**argv) {
    int last=argc>1?atoi(argv[1]):26;
    if(last<8||last>29)return 1;
    int lim=(1<<last)+128;
    expanded=argc>2;
    phi.init(lim);
    cout<<"j\tclean\tr\tmode\tcount\thalf\ttiny\ttinymax\tn\tv\tK\tgapv2\tlevels\tscore2^97\n";
    for(int j=8;j<=last;++j)scan(j);
}
