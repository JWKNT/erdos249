// Reproduce the tuple search. Pipe its output as an argument to cert3.py.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
using namespace std;
using Mask=__uint128_t;
constexpr int primes[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47};
constexpr int J=7, MAX=30;
constexpr int T=69, target=50;
int D,t0,R[14],nr,minD,highD;
Mask good[14][48][MAX], valid[15][MAX];
bool solve(int i){
 if(i==14)return true;
 const auto p=primes[i];
 for(int r=0;r<p;++r){
  Mask all=0,removed=0;
  for(int j=0;j<nr;++j){
   Mask m=valid[i][j],t=m&good[i][r][j];
   valid[i+1][j]=t;
   all|=t;removed|=t^m;
  }
  if(__builtin_popcountll(all)+__builtin_popcountll(all>>64)<target)continue;
  R[i]=r;
  if(solve(i+1))return true;
  if(!removed)return false;
 }
 return false;
}
int main(){
 minD=max(2*T-127,0);highD=T;
 // Choose z+t0=d*x with d=2^j*3^k and the form (1152/d)n+(2x+1).
 // At 3, branch over n mod 3 directly. At other odd primes, branch
 // over -1152n and multiply each form by d before testing.
 for(D=highD;D>=minD;--D)for(t0=0;t0<128*9;++t0){
  nr=0;
  for(int j=0;j<=J;++j)for(int t=1;t<=9;t*=3){
    if(t>1 && !j)continue;
    int d=(1<<j)*t;
    int l=(j?D-T:0),h=(j?T:D);
    if(t>1){
      l=D-T/2;h=T/2;
      if(j==1){l=max(l,0);h=min(h,D);}
    }
    if(l>h)continue;
    int z0=(l+t0)>=0?((l+t0+d-1)/d)*d-t0:((l+t0)/d)*d-t0;
    if(z0>h)continue;
    int s=nr++;
    for(int i=0;i<14;++i)for(int r=0;r<primes[i];++r)good[i][r][s]=~Mask(0);
    valid[0][s]=0;
    for(int z=z0;z<=h;z+=d) {
      Mask bit=Mask(1)<<(z+T-D);valid[0][s]|=bit;
      for(int i=0;i<14;++i){
       int p=primes[i];
       if(p==3){
        int b=2*(z+t0)/d+1,A=128*9/d;
        for(int r=0;r<p;++r)if((A*r+b)%p==0)good[i][r][s]^=bit;
       }else good[i][((2*(z+t0)+d)%p+p)%p][s]^=bit;
      }
    }
  }
  if(solve(0)){printf("%d %d %d %d %d",T,0,D,t0,target);for(int x:R)printf(" %d",x);puts("");return 0;}
 }
}
