// c++ -std=c++17 -O3 tolerance.cpp -o tolerance && ./tolerance > tolerance.tsv 2> tolerance-witness.tsv
#ifdef NDEBUG
#error assertions needed
#endif
#include <algorithm>
#include <cstdlib>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>
using namespace std;
using i64 = int64_t;
using u64 = uint64_t;
constexpr i64 U=1LL<<32;
constexpr int maxd=15;
int v2(u64 x){assert(x);return __builtin_ctzll(x);}
struct E{
 int n,v,A,J;
 i64 e;
 int gap() const{return n-v;}
};
struct Tot {
 int lo;
 vector<int> a;
 Tot(int l,int h):lo(l),a(h-l+1){
  iota(a.begin(),a.end(),lo); auto rem=a;
  for(int p=2;p*p<=h;++p){
   bool prime=true;for(int d=2;d*d<=p;++d)if(p%d==0){prime=false;break;}
   if(!prime)continue;
   for(int i=(-lo%p+p)%p;i<(int)a.size();i+=p){
      a[i]-=a[i]/p;
      do rem[i]/=p; while(rem[i]%p==0);
   }
  }
  for(int i=0;i<(int)a.size();i++){
    if(rem[i]>1)a[i]-=a[i]/rem[i];
    assert(!(a[i]&1));a[i]/=2;
  }
 }
 int operator()(int i)const{return a[i-lo];}
};
bool under(i64 e,int d,int err){
 i64 q=U>>d; assert(abs(e)+err<=q || abs(e)-err>=q);
 return abs(e)+err<=q;
}
void run(int j,int lo,int hi,const char *label){
 int X=1<<j,N=hi-lo+1;
 Tot a(lo-64,hi+96);
 vector<i64> tail(N);
 vector<u64> prefix(N);
 i64 t=0;u64 p=0;
 for(int i=hi+96;i>=lo;--i){t=(t+U*a(i))/2;if(i<=hi)tail[i-lo]=t;}
 for(int i=lo-64;i<=hi;++i){if(i>=lo)prefix[i-lo]=p;p=2*p+a(i);}
 vector<E> candidates;
 {
  vector<u64> order;order.reserve(N);
  for(int i=lo;i<=hi;++i){
    u64 z=prefix[i-lo]; if(!z)continue;
    u64 key=((2*a(i)+a(i+1))*4ULL+(i%4))*8+z%8;
    order.push_back((key<<26)+i-lo);
    assert((order.back()>>26)==key);
  }
  sort(order.begin(),order.end());
  for(int i=0,begin=0;i<(int)order.size();i++){
    if((order[begin]>>26)!=(order[i]>>26))begin=i;
    int n=int(order[i]% (1<<26))+lo;
    for(int h=begin;h<i;h++){
      int v=int(order[h]% (1<<26))+lo;
      u64 z=prefix[n-lo]-prefix[v-lo];
      int A=a(n)-a(v);
      if(!A||!z||v2(z)>61||v2(abs(A))>=6||v2(prefix[n-lo])!=v2(prefix[v-lo]))continue;
      assert((n-v)%4==0&&2*A+a(n+1)-a(v+1)==0);
      i64 T=tail[n-lo]-tail[v-lo];
      i64 J=((abs(T)+U/2)/U)*(T<0?-1:1);
      assert(abs(T-J*U)+2<=U/2);
      if(J)candidates.push_back({n,v,A,(int)J,T-J*U});
    }
  }
 }
 sort(candidates.begin(),candidates.end(),[](E a,E b){return a.n!=b.n?a.n<b.n:a.v>b.v;});
 // For odd witnesses, odd a(i) iff i=p^k or 2p^k, p=3 mod 4 (all i>4).
 int B=2*X+2;vector<bool> odd(B+1),composite(B+1);
 for(int r=2;r<=B;r++)if(!composite[r]){
   if(r<=B/r)for(int h=r*r;h<=B;h+=r)composite[h]=true;
   if(r%4==3)for(i64 z=r;z<=B;z*=r){odd[z]=true;if(2*z<=B)odd[2*z]=true;}
 }
 auto Kodd=[&](E b){
  for(int K=X;K<=X+X/200;K++){
    int i=b.n-1-K,l=b.v-1-K;
    assert(K+5<=l&&l<i&&i<=2*K+2&&i<=B);
    if(odd[i]!=odd[l])return K;
  }
  assert(false);return 0;
 };
 for(int R:{3,4,5,6})for(int mode=0;mode<=1;mode++){
  int mod=1<<R;
  vector<E> pool;
  for(auto b:candidates){
    auto z=prefix[b.n-lo]-prefix[b.v-lo];
    if(z%mod||v2(abs(b.A))>=R)continue;
    if(!mode&&(v2(prefix[b.n-lo])<1||v2(prefix[b.n-lo])>10||(b.J&1)
      ||v2(a(b.n))>=10||v2(a(b.n+1))>=10||v2(a(b.v))>=10||v2(a(b.v+1))>=10))continue;
    assert(v2(2*z+u64(b.A))==v2(abs(b.A))&&v2(4*z)==v2(z)+2);
    pool.push_back(b);
  }
  if(j==23 && mode)continue;
  auto record=[&](const char* test,int d,int K,int K4,E x,E y){
    fprintf(stderr,"%s\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%lld\n",
         label,j,R,mode?"open":"wide",test,d,K,K4,x.n,x.v,x.J,y.n,y.v,y.J,(long long)(y.e-x.e));
  };
  for(int d=1;d<=maxd;d++){
   vector<bool> used(N);vector<E> edges;
   int singlesplit=0;
   for(auto b:pool){
     if(used[b.n-lo]||used[b.v-lo]||!under(b.e,d,2))continue;
     Kodd(b);
     edges.push_back(b);used[b.n-lo]=used[b.v-lo]=true;
     singlesplit+=b.J%mod!=0;
   }
   sort(edges.begin(),edges.end(),[](E a,E b){return a.gap()!=b.gap()?a.gap()<b.gap():a.n<b.n;});
   int groups=0,split=0,copies=0;
   for(int i=0,h;i<(int)edges.size();i=h){
     E b=edges[i];bool diff=false;
     for(h=i+1;h<(int)edges.size()&&edges[h].gap()==b.gap();h++)diff|=(edges[h].J-b.J)%mod!=0;
     if(h==i+1)continue;
     int K=Kodd(b);
     assert(K+edges[h-1].n-b.n+5<=b.v-1-K);
     if(d>=8&&!groups)record("both",d,K,0,b,edges[i+1]);
     ++groups;split+=diff;copies+=h-i;
   }
   printf("%s\t%d\t%d\t%s\tboth\t%d\t%zu\t%d\t%d\t%d\t%d\n",label,j,R,mode?"open":"wide",d,edges.size(),singlesplit,groups,copies,split);
  }
  // Match individually strict copies with even nonzero J difference,
  // one strict four-site difference and the prescribed smaller tolerance.
  sort(pool.begin(),pool.end(),[](E a,E b){return a.gap()!=b.gap()?a.gap()<b.gap():a.n<b.n;});
  for(int d=3;d<=maxd;d++){
   vector<bool> used(N);
   int rows=0,split=0,groups=0,splitgroups=0;
   for(int i=0,h;i<(int)pool.size();i=h){
     int nr=0,ns=0;
     for(h=i;h<(int)pool.size()&&pool[h].gap()==pool[i].gap();h++){
      E y=pool[h];if(used[y.n-lo]||used[y.v-lo])continue;
      for(int k=h-1;k>=i;k--){
       E x=pool[k];
       if(used[x.n-lo]||used[x.v-lo]||y.v==x.n||x.J==y.J||(x.J-y.J)%2||(x.A-y.A)%mod==0||!under(y.e-x.e,d,4))continue;
       u64 z=prefix[y.n-lo]-prefix[y.v-lo]-prefix[x.n-lo]+prefix[x.v-lo];
       if(!z||v2(z)>61)continue;
       assert(!(z%mod)&&v2(2*z+(y.A-x.A))==v2(abs(y.A-x.A))&&v2(4*z)==v2(z)+2);
       int K=Kodd(x); assert(K+y.n-x.n+5<=x.v-1-K);
       used[x.n-lo]=used[x.v-lo]=used[y.n-lo]=used[y.v-lo]=true;
       nr++;bool hit=(y.J-x.J)%mod!=0;ns+=hit;
       int K4=X;
       while(K4<=X+X/200 && !(odd[x.n-1-K4]^odd[x.v-1-K4]^odd[y.n-1-K4]^odd[y.v-1-K4])) ++K4;
       assert(K4<=X+X/200&&K4+5<=x.v-1-K4&&y.n-1-K4<=2*K4+2);
       if(d>=10&&rows+nr==1)record("diff",d,K,K4,x,y);
       break;
      }
     }
     rows+=nr;split+=ns;groups+=nr>0;splitgroups+=ns>0;
   }
   printf("%s\t%d\t%d\t%s\tdiff\t%d\t%d\t%d\t%d\t%d\t%d\n",label,j,R,mode?"open":"wide",d,rows,split,groups,rows*2,splitgroups);
  }
 }
 fflush(stdout);
}
int main(){
 puts("band\tlog2X\tR\tmode\ttest\td\trows\tnonzero\tgaps\tcopies\tsplit_gaps");
 fprintf(stderr,"band\tlog2X\tR\tmode\ttest\td\tK\tK4\tn0\tv0\tJ0\tn1\tv1\tJ1\tscaled_error\n");
 run(23,(24*(1<<23)+9)/10,27*(1<<23)/10,"core");
 for(int j:{24,25}){
  int X=1<<j;run(j,5*X/2,int(299LL*X/100),"broad");
 }
}
