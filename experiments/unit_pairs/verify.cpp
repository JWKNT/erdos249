// Independent exhaustive check of pairs.txt over [4,2^22].
// Use a linear totient sieve and direct low-bit sums, then match by hash buckets.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <tuple>
#include <vector>
using namespace std;
using U=uint64_t;
using Hit=tuple<int,U,int,int,int,int>;
int main(){
    constexpr int X=1<<22,lim=3*X+2;
    vector<int> phi(lim+1), primes;
    for (int i=2;i<=lim;i++) {
        if(!phi[i]) { primes.push_back(i); phi[i]=i-1; }
        for(int p:primes){
            if(i>lim/p)break;
            if(i%p==0){phi[i*p]=p*phi[i];break;}
            phi[i*p]=(p-1)*phi[i];
        }
    }
    vector<Hit> hits;
    int first=4;
    cout<<"log2_M first_K last_K endpoint_pairs candidate_depths solutions\n";
    for(int m=4;m<=44;++m){
        U M=U(1)<<m;
        int last=first;
        while(last<X && U(last+1)*(last+1)<2*M)++last;
        int L=2*first+3,R=3*last+2,count=R-L+1;
        int slots=1;
        while(slots<count/2)slots*=2;
        vector<int> heads(slots,-1),next(count);
        vector<U> label(count);
        int pairs=0;
        U tries=0;
        auto before=hits.size();
        for(int f=L;f<=R;f++){
            U w=0;
            for(int j=0;j<m;j++) w+=U(phi[f-j]/2)<<j;
            label[f-L]=w&(M-1);
            int b=int((w&(M/2-1))%slots);
            for(int c=heads[b];c>=0;c=next[c]) {
                if((label[c]^label[f-L])!=M/2)continue;
                int e=c+L;
                bool any=false;
                for(int k=first;k<=last;k++){
                    if(e-k<k+3 || f-k>2*k+2)continue;
                    any=true;++tries;
                    int t=phi[e-k]-phi[f-k];
                    if(t==2 || t==-2) {
                        if(phi[e-k+1]==phi[f-k+1]) {
                            cerr<<"Unexpected F1 cancellation at "<<k<<'\n';
                            return 1;
                        }
                        hits.emplace_back(k,M,e,f,t/2,-t/2);
                    }
                }
                pairs+=any;
            }
            next[f-L]=heads[b];heads[b]=f-L;
        }
        cout<<m<<' '<<first<<' '<<last<<' '<<pairs<<' '<<tries<<' '<<(hits.size()-before)<<'\n';
        first=last+1;
    }
    sort(hits.begin(),hits.end());
    ifstream f("pairs.txt"); string line;getline(f,line);
    for(Hit t:hits){
        int k,e,a,s,r; U M;
        if(!(f>>k>>M>>e>>a>>s>>r) || Hit(k,M,e,a,s,r)!=t)return 1;
    }
    f>>ws;
    if(!f.eof())return 1;
    cerr<<hits.size()<<" verified witnesses.\n";
}
