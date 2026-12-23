// All positive prime anchors. Exact counts at the top modulus and coverage below.
#include "midpoint_search.hpp"

int main(int argc, char** argv) {
    int lo=argc>1?std::stoi(argv[1]):7, hi=argc>2?std::stoi(argv[2]):17;
    if (lo<7 || hi<lo || hi>19) return 2;
    int X=1<<hi;
    std::vector<int> a(3*X+3);
    std::iota(a.begin(),a.end(),0);
    for(int p=2;p<=3*X+2;++p) if(a[p]==p)
        for(int n=p;n<=3*X+2;n+=p) a[n]-=a[n]/p;
    std::vector<U> label(a.size());
    for(int n=3;n<=3*X+2;++n) {
        a[n]/=2;
        label[n]=2*label[n-1]+a[n];
    }
    std::cout<<"K\tanchor\tlow6\tv2\ttop_hits\tmissing\n";
    for(int s=lo;s<=hi;++s) {
        int k=1<<s;
        Test t(k,a,label,true);
        int h=0;
        U half=U(1)<<(t.d-1);
        for(int n=k+3;n<=2*k+2;++n) if((n&3)==3 && a[n]==(n-1)/2) {
            U x=t.odd.at(h++), seen=0, top=0;
            // Match all low l bits. Keep unordered nonzero signed pairs once.
            for(int j=0;j<int(t.even.size());++j) {
                if ((seen&(t.N-1))!=U(t.N-1)) {
                    U low=seen|(t.all^U(t.N-1));
                    t.add(low,x,j);
                    seen|=low&(t.N-1);
                }
                U y=x+t.even[j];
                for(int i=t.heads[(-y)&(t.N-1)];i>=0;i=t.next[i]) {
                    if(j && (i+1)/2<=(j+1)/2) continue;
                    U w=(y+t.even[i])&t.all;
                    seen|=w&-w;
                    top+=w==half;
                }
            }
            int valuation=__builtin_ctzll(x|(half<<1));
            std::cout<<k<<'\t'<<n<<'\t'<<(x&63)<<'\t'<<valuation<<'\t'
                     <<top<<'\t'<<(t.all^seen)<<'\n';
        }
        std::cout.flush();
    }
}
