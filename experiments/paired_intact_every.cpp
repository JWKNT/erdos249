// Certify the two lower bounds in paired-intact-every.md, section 7.
// Angles are indexed in units of pi/M. Probability arithmetic uses
// scale S and lower bounds on negative log probabilities use scale U.
#include <algorithm>
#include <functional>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using I=long long;
using W=__int128;
const int M=2048, U=10000, H=2*M;
const I S=100000000000000LL, pi0=314159265358979LL;
const I t=1398*S/1000,f=44904057000000LL,g=31544216000000LL;
I mul(I a,I b) {return W(a)*b/S;}
I ex(I x,bool cosine=false){
 I sum=0,term=S;
 for(int i=0;i<=40;i++) {
  if(!cosine) sum+=term;
  else if(i%2==0) sum+=(i%4==0 ? term:-term);
  term=mul(term,x)/(i+1);
 }
 return sum;
}
int unroll(int i){
 if(i<0) i+=H;
 if(i>=H)i-=H;
 return min(i,H-i);
}
I p[M+1], jcost[M+1], alpha[H], beta[H];
int c[M+1][M+1], a[M+1];
int main(){
 // bounds[l] rounds (1 - 1/U)^l down at each multiplication.
 vector<I> bounds(4*U+1,S);
 for(int i=1;i<=4*U;i++) bounds[i]=bounds[i-1]-(bounds[i-1]+U-1)/U;
 auto nlog=[&](I x){
  return int(upper_bound(bounds.begin(),bounds.end(),min(x,S),greater<I>())-bounds.begin())-1;
 };
 // Tabulate upper branch probabilities and lower normalizer costs.
 for(int i=0;i<=M;i++){
  I x=mul(t,ex(i*pi0/M,true));
  p[i]=I(W(S)*S/(S+ex(-2*x)))+S/1000000;
  a[i]=nlog(p[i]);
  I y=f+mul(g,2*mul(ex(i*pi0/M,true),ex(i*pi0/M,true))-S);
  jcost[i]=max(0,nlog(mul((ex(x)+ex(-x))/2,ex(-y))+S/1000000)-1);
 }
 for(int i=0;i<=M;i++)for(int j=0;j<=M;j++)
  c[i][j]=nlog(p[i]+p[j]-mul(p[i],p[j]));
 I best=100000,avg=100000;
 // Enlarge each radius by the cell width for the two angular parameters.
 for(int h=0;h<400;h++){
  for(int j=0;j<H;j++){
   int ix=unroll(j);
   alpha[j]=max(0,ix-h-2);
   beta[j]=*min_element(jcost+alpha[j],jcost+min(M,ix+h+2)+1);
  }
  I acc=0;
  for(int d=0;d<M/2;d++){
   // The three alternatives correspond to one eligible root on the
   // first edge, one on the second, or one on both edges.
   I sum=0;
   for(int w=0;w<M;w++){
    int u=w+d+1,v=w-d+(w<d?H:0);
    auto i=alpha[u],j=alpha[v];
    sum+=min(min(a[i]+beta[u],a[j]+beta[v]),c[i][j]+beta[u]+beta[v]);
   }
   acc+=sum;
   I x=d*pi0/M, r=h*pi0/M;
   best=min(best,sum/M+mul(8500*S,r)/S+mul(8000*S,mul(x,x))/S);
  }
  avg=min(avg,acc/(M*(M/2))+mul(7000*S,h*pi0/M)/S);
 }
 cout<<best<<" "<<avg<<endl;
 assert(best>=7970&&avg>=4740);
}
