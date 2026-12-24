// All returns at gaps one and two, 101 <= n <= 10^8.
// Each block computes totients by removing all prime factors <= sqrt(limit+1).
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <iostream>
#include <vector>
using namespace std;

constexpr int limit=100000000, block=500000;
int phi_one(int n) {
    int ans=n;
    for(int p=2;p*p<=n;++p) if(n%p==0){
        ans-=ans/p;
        while(n%p==0)n/=p;
    }
    return n>1?ans-ans/n:ans;
}
bool prime(int n){return n>1 && phi_one(n)==n-1;}
bool family(int n){
    if((n-26)%216)return false;
    int t=(n-26)/216;
    int p=9*t+1;
    return t>0 && prime(p) && prime(8*t+1) && prime(12*p+1) && prime(24*p+1);
}
int level(uint64_t p){
    if(!p)abort();
    return 1+__builtin_ctzll(p);
}
struct Counts {
    int total=0, constant=0, drops=0, odd=0, fixed=0;
    void see(int n,int g,bool same,int m,int b){
        ++total;
        if(same){++constant;return;}
        if(m<=b)return;
        ++drops;
        if(m==3 && b==2)++fixed;
        for(int k=max(n/3+1,m+2);2*k+6<=n-g;++k){
            if((phi_one(n-1-k)-phi_one(n-g-1-k))%4){
                ++odd;break;
            }
        }
    }
    void print(int end,int g,int which){
        cout<<end<<'\t'<<g<<'\t'<<which<<'\t'<<total<<'\t'<<constant
            <<'\t'<<drops<<'\t'<<odd<<'\t'<<fixed<<'\n';
    }
};
int main(int argc,char **argv){
    bool list=(argc==2 && string(argv[1])=="--outside");
    if(argc>1 && !list)return 1;
    vector<int> primes;
    for(int p=2;p*p<=limit+1;++p)if(prime(p))primes.push_back(p);
    vector<int> value(block),rem(block);
    // Before reading n+1, slot j is n-j. Prefix arithmetic is modulo 2^64.
    array<int,4> a{};
    array<uint64_t,4> pre{};
    Counts stats[3][2];
    int end=1000;
    if(list)cout<<"n\td\tbefore\tmiddle\tK\tcross_residual\n";
    else cout<<"through\tgap\tfamily\treturns\tconstant\tdrops\todd_drops\tlevels_325\n";
    for(int low=1;low<=limit+1;low+=block){
        int size=min(block,limit+2-low);
        for(int i=0;i<size;++i)value[i]=rem[i]=low+i;
        for(int p:primes)for(int i=(p-low%p)%p;i<size;i+=p){
            value[i]-=value[i]/p;
            do rem[i]/=p;while(rem[i]%p==0);
        }
        for(int i=0;i<size;++i){
            if(rem[i]>1)value[i]-=value[i]/rem[i];
            int n=low+i-1, next=value[i]/2;
            uint64_t updated=2*pre[0]+next;
            if(n>=101){
                for(int g:{1,2}){
                    int d=a[0]-a[g];
                    if(2*d+next-a[g-1])continue;
                    int m=level(pre[1]-pre[g+1]),b=level(pre[0]-pre[g]);
                    if(level(updated-pre[g-1])!=m+2)abort();
                    bool special=g==2 && family(n);
                    if(list && g==2 && !special){
                        int k=max(n/3+1,m+2);
                        while(2*k+6<=n-g && (phi_one(n-1-k)-phi_one(n-g-1-k))%4==0)
                            ++k;
                        if(2*k+6>n-g)k=0;
                        cout<<n<<'\t'<<d<<'\t'<<m<<'\t'<<b<<'\t'<<k<<'\t'
                            <<4*a[0]-2*a[1]<<'\n';
                    }
                    stats[g][special].see(n,g,d==0,m,b);
                }
                if(!list && n==end){
                    stats[1][0].print(n,1,0);
                    stats[2][0].print(n,2,0);
                    stats[2][1].print(n,2,1);
                    end*=10;
                }
            }
            for(int j=3;j>=1;--j){a[j]=a[j-1];pre[j]=pre[j-1];}
            a[0]=next;pre[0]=updated;
        }
    }
}
