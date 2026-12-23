// Exhaust every support-two F0=1 midpoint witness over depths 4..last.
// Compile with c++ -O3 -std=c++17 pairs.cpp -o pairs.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using U = uint64_t;
int main(int argc, char** argv) {
    if(argc!=2) { cerr<<"usage: pairs last_K\n"; return 2; }
    int last=stoi(argv[1]);
    if(last<4 || last>4194304) {
        cerr<<"last_K must be in [4,4194304]\n"; return 2;
    }
    vector<int> a(3*last+3);
    iota(a.begin(),a.end(),0);
    for(int p=2;p<(int)a.size();++p) if(a[p]==p)
        for(int n=p;n<(int)a.size();n+=p) a[n]-=a[n]/p;
    for(int &v:a) v/=2;
    cout<<"K M e f y_e y_f\n";
    int low=4;
    for(U mod=16;low<=last;mod*=2) {
        int high=low;
        while(high<last && U(high+1)*(high+1)<2*mod) ++high;
        int start=2*low+3,end=3*high+2;
        // For all k in this band k>=log2(mod). The first low terms
        // already give the exact weighted residue at endpoint start.
        U w=0;
        vector<pair<U,int>> labels;
        labels.reserve(end-start+1);
        for(int n=start-low+1;n<=end;++n) {
            w=(2*w+a[n])&(mod-1);
            if(n>=start) labels.emplace_back(w,n);
        }
        sort(labels.begin(),labels.end());
        vector<tuple<int,int,int,int>> answers;
        size_t j=0;
        for(size_t i=0;i<labels.size() && labels[i].first<mod/2;++i) {
            const U need=labels[i].first+mod/2;
            while(j<labels.size() && labels[j].first<need) ++j;
            for(size_t t=j;t<labels.size() && labels[t].first==need;++t) {
                auto [e,f]=minmax(labels[i].second,labels[t].second);
                const int from=max(low,f/3), to=min(high,(e-3)/2);
                for(int k=from;k<=to;++k) {
                    int diff=a[e-k]-a[f-k];
                    if(diff==1 || diff==-1) answers.emplace_back(k,e,f,diff);
                }
            }
        }
        sort(answers.begin(),answers.end());
        for(auto [k,e,f,sign]:answers)
            cout<<k<<' '<<mod<<' '<<e<<' '<<f<<' '<<sign<<' '<<-sign<<'\n';
        low=high+1;
    }
}
