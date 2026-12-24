// Find a common anchor for prescribed extra gains using the residue test.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;
using Wide = __int128;
constexpr int last=26, terms=48, maxG=8;
vector<unsigned> phi((1<<last)+100);
struct Point { Wide tail; int n, value, old, level; };

int depth(int n, int lo, int hi, const array<int,maxG>& v, int g){
    int start=(hi+1)/3;
    for(int k=start+((n-start)&3); 2*k+6<=lo && k<=start+10000; k+=4) {
        if(phi[n-1-k]!=unsigned(n-2-k))continue;
        bool ok=true;
        for(int r=0;r<g;r++) if(phi[v[r]-1-k]%4){ok=false;break;}
        if(ok)return k;
    }
    return 0;
}

void scan(int j){
    vector<Point> p;
    int lo=1<<(j-1), hi=1<<j;
    uint64_t old=0,pre=0;
    for(int n=lo-32;n<hi;n++){
        if(n>=lo && phi[n-1]==unsigned(n-2)){
            Wide tail=0;
            for(int i=1;i<=terms;i++)tail=2*tail+phi[n+1+i]/2;
            p.push_back({tail,n,int(phi[n]),int(old&0x7fffffff),countr_zero(phi[n+1])});
        }
        old=pre;
        pre=2*pre+phi[n]/2;
    }
    sort(p.begin(),p.end(),[](auto& a,auto& b){return tie(a.value,a.n)<tie(b.value,b.n);});
    struct Best {
        int count=0,n=0,m=0,k=0;
        array<int,maxG> v{};
        Wide score=Wide(1)<<120;
    };
    array<Best,maxG> best;
    for(size_t i=0,i0=0;i<p.size();i++){
        const auto& a=p[i];
        if(i==0 || a.value!=p[i-1].value)i0=i;
        int m=a.level-2;
        if(m<1 || m>16)continue;
        for(int g=1;g<=maxG;g++){
            int mask=(1<<(m+g-1))-1;
            if(a.old&mask)break;
            array<int,maxG> v{};
            array<Wide,maxG> err{};
            for(size_t l=i0;l<p.size()&&p[l].value==a.value;l++){
                const auto& b=p[l];
                if(b.level<m+3+g || (b.old&mask) || 10*abs(a.n-b.n)>a.n)continue;
                int x=a.n-b.n+int(phi[a.n+1]/4);
                int r=countr_zero(unsigned(x))-m;
                if(r<1 || r>g)continue;
                Wide raw=a.tail-b.tail;
                if(raw<0)raw=-raw;
                Wide bound=(2*raw+max(a.n,b.n)+51)<<(32-(m+2+r));
                if(!v[r-1]||bound<err[r-1]){v[r-1]=b.n;err[r-1]=bound;}
            }
            if(find(v.begin(),v.begin()+g,0)!=v.begin()+g)break;
            int low=min(a.n,*min_element(v.begin(),v.begin()+g));
            int high=max(a.n,*max_element(v.begin(),v.begin()+g));
            int k=depth(a.n,low,high,v,g);
            if(!k)continue;
            Wide score=*max_element(err.begin(),err.begin()+g);
            auto& s=best[g-1];
            s.count++;
            if(score<s.score){s.n=a.n;s.m=m;s.k=k;s.v=v;s.score=score;}
        }
    }
    for(int g=1;g<=maxG;g++){
        auto& s=best[g-1];
        if(!s.count)continue;
        cout<<j<<'\t'<<g<<'\t'<<s.count<<'\t'<<s.n<<'\t'<<s.m<<'\t'<<s.k;
        for(int v:s.v)cout<<'\t'<<v;
        cout<<'\n';
    }
    cout.flush();
}
int main(){
    iota(phi.begin(),phi.end(),0u);
    for(unsigned p=2;p<phi.size();p++)if(phi[p]==p)
        for(unsigned n=p;n<phi.size();n+=p)phi[n]-=phi[n]/p;
    cout<<"j\tG\tanchors\tn\tm\tK\tv1\tv2\tv3\tv4\tv5\tv6\tv7\tv8\n";
    for(int j=12;j<=last;j++)scan(j);
}
