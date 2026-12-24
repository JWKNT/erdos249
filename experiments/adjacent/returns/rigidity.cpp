// Sieve the exponents in the residual-48 classification.
// Compile with c++ -O3 -std=c++17. No external libraries.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Pair = pair<int,int>;
using I = int64_t;
constexpr int base=27720;
bool prime(int n){
    for(int d=2;d<=n/d;++d) if(n%d==0) return false;
    return n>=2;
}
vector<int> moduli(int m,int previous){
    vector<int> primes;
    auto add=[&](int d){
        if(previous%d && prime(2*d+1)) primes.push_back(2*d+1);
    };
    for(int d=1;d<=m/d;d++) if(m%d==0){
        add(d);
        if(d<m/d) add(m/d);
    }
    sort(primes.begin(),primes.end());
    return primes;
}
I power(I a,int e,int p){
    I result=1;
    for(;e;e/=2,a=a*a%p) if(e%2) result=result*a%p;
    return result;
}
int residue(I x,I y,int p){
    I diff=y-x;
    return (diff*diff-4*(x-1)+4LL*p)%p;
}
// Use full period tables for the larger searches and Euler's
// criterion for individual tests when there are few pairs to lift.
struct Filter{
    int p;
    vector<int> xs,ys;
    vector<uint8_t> sq;
    Filter(int z,bool tables):p(z){
        if(!tables) return;
        sq.resize(p);
        int a=1;
        do{xs.push_back(a);a=4LL*a%p;}while(a!=1);
        do{ys.push_back(6LL*(a-1)%p);a=9LL*a%p;}while(a!=1);
        for(I i=0;i<p;i++) sq[i*i%p]=1;
    }
    bool ok(int j,int k) const{
        if(!sq.empty()) return sq[residue(xs[j%xs.size()],ys[k%ys.size()],p)];
        int d=residue(power(4,j,p),6*(power(9,k,p)-1)%p,p);
        return power(d,(p-1)/2,p)!=p-1;
    }
};
vector<Pair> stage(const vector<Pair>& old,int L,int r){
    int M=L*r;
    vector<Filter> tests;
    for(int p:moduli(M,L)) tests.emplace_back(p,old.size()*r*r>size_t(p/3));
    vector<Pair> out;
    for(auto [j,k]:old)
        for(int a=j;a<M;a+=L) for(int b=k;b<M;b+=L){
            if(!a||!b) continue;
            bool ok=true;
            for(const auto &f:tests) if(!f.ok(a,b)){ok=false;break;}
            if(ok) out.emplace_back(a,b);
        }
    return out;
}
// The only permitted projections modulo 27720 and the test prime.
bool expected(int j,int k,int L){
    return (k%L==1 && (j-3)%(L/2)==0)
        || ((k+1)%L==0 && (j-1)%(L/4)==0);
}
int main(){
    cout<<"r\tmultiple\tremaining\tspecial\n";
    for(int r=13;r<=149;++r) if(prime(r)){
        int L=1;
        vector<Pair> V={{0,0}};
        // First lift discards r|j or r|k.
        for(int q:{r,2,2,2,3,3,5,7,11}){
            V=stage(V,L,q);
            L*=q;
        }
        auto good=[&](){return all_of(V.begin(),V.end(),[&](Pair z){
            return expected(z.first,z.second,r*base);});};
        for(int q:{2,2,3,5}){
            if(good()) break;
            V=stage(V,L,q);
            L*=q;
        }
        if(!good()) throw runtime_error("unexpected lift "+to_string(r));
        // In the six special base classes include all lifts, even r|jk.
        vector<Pair> special;
        for(int j=0;j<base;++j) for(int k:{1,base-1})
            if(expected(j,k,base)) special.emplace_back(j,k);
        if(special.size()!=6) throw runtime_error("base");
        auto all=stage(special,base,r);
        for(auto [j,k]:all) if(!expected(j,k,base*r))
            throw runtime_error("special lift "+to_string(r));
        cout<<r<<'\t'<<L/(base*r)<<'\t'<<V.size()<<'\t'<<all.size()<<endl;
    }
}
