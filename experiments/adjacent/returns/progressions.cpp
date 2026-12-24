// Scan the central dyadic box of cofactor progressions in progression-labels.md.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using I=int64_t;

int inverse(int u,int w){
    int a=u,b=w,x=1,y=0;
    while(b){int q=a/b; a-=q*b; x-=q*y; swap(a,b); swap(x,y);}
    if(a!=1) return -1;
    return (x%w+w)%w;
}
void scan(int power){
    int X=1<<power,lo=(12*X+4)/5,hi=(27LL*X)/10;
    int k=(3*power)/8;
    int L=1<<k;
    while(I(L)*L*L*L > (I(1)<<(power+power/2))) --L;
    // floor(X^(3/8)), computed by comparing the fourth powers with
    // floor(sqrt(X^3)). The powers in this scan are even.
    while(I(L+1)*(L+1)*(L+1)*(L+1)<=(I(1)<<(power+power/2))) ++L;
    if(L<2) return;
    vector<uint32_t> phi(hi+1);
    iota(phi.begin(),phi.end(),0);
    for(int p=2;p<=hi;p++) if(phi[p]==uint32_t(p))
        for(int j=p;j<=hi;j+=p) phi[j]-=phi[j]/p;
    uint32_t prefix=0;
    for(int n=3;n<=hi;n++){
        uint32_t term=phi[n]/2;
        phi[n]=prefix;
        prefix=2*prefix+term;
    }
    for(int b:{k,k+4,k+8}){
        int mask=(1<<b)-1;
        I starts=0,tests=0,equal=0,sumMax=0,global=0,repeated=0,boxes=0;
        vector<int> freq(mask+1),used;
        for(int n=lo;n<=hi;++n) global+=2*freq[phi[n]&mask]++;
        fill(freq.begin(),freq.end(),0);
        for(int u=L;u<2*L;u++) for(int w=L;w<2*L;w++){
            int inv=inverse(u,w);
            if(inv<0) continue;
            int step=u*w,first=lo+((u*(w-inv)-lo)%step+step)%step;
            if(first>hi) continue;
            if(first%u || (first+1)%w) throw 1;
            int peak=0,prev=-1;
            for(int n=first;n<=hi;n+=step){
                int a=phi[n]&mask;
                if(freq[a]==0) used.push_back(a);
                peak=max(peak,++freq[a]);
                starts++;
                if(prev>=0){tests++; equal+=prev==a;}
                prev=a;
            }
            for(int a:used) freq[a]=0;
            used.clear();
            boxes++;
            sumMax+=peak;
            repeated+=peak>1;
        }
        cout<<X<<'\t'<<L<<'\t'<<b<<'\t'<<boxes<<'\t'<<starts<<'\t'<<sumMax
            <<'\t'<<repeated<<'\t'<<tests<<'\t'<<equal<<'\t'<<global<<'\t'
            <<I(hi-lo+1)*(hi-lo)<<'\n';
    }
}
int main(){
    cout<<"X\tL\tbits\tprogressions\tpoints\tmax_total\trepeat_progressions\tone_step\tone_step_equal\tglobal_equal\tglobal_pairs\n";
    for(int a=12;a<=24;a+=2) scan(a);
}
