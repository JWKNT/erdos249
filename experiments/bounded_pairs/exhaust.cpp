// Exhaust the relaxed T=68 problem of optimality.md.
// Exit code 0 certifies exhaustion. Exit code 1 means a candidate survives.
#include <algorithm>
#include <array>
#include <bitset>
#include <iostream>
#include <numeric>
#include <vector>

namespace {
constexpr int T=68, target=50;
constexpr int N=128*27;
constexpr int primes[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47};
constexpr int np=14, maxLevels=32, width=2*T+1;
using Mask=std::bitset<width>;
using List=std::array<Mask,maxLevels>;
List allowed[np][48], live[np+1];
int d[maxLevels], distanceLimit[maxLevels][maxLevels];
int levels, D;
Mask window[width];
unsigned long long boxes=0, leaves=0;

struct Position {
    int pos;
    std::vector<int> choices;
};

bool choose(const std::vector<Position>& positions, int i, int remaining,
            std::vector<std::pair<int,int>>& selected) {
    if (remaining==0) return true;
    if (int(positions.size())-i<remaining) return false;
    const int z=positions[i].pos;
    for(int k:positions[i].choices) {
        bool ok=true;
        for(auto [w,l]:selected)
            if(std::abs(w-z)>distanceLimit[k][l]) { ok=false; break; }
        if(!ok) continue;
        selected.emplace_back(z,k);
        if(choose(positions,i+1,remaining-1,selected)) return true;
        selected.pop_back();
    }
    return choose(positions,i+1,remaining,selected);
}

bool compatible() {
    ++leaves;
    std::vector<Position> positions;
    for(int z=0;z<=2*T-D;++z) {
        Position p{z,{}};
        for(int k=0;k<levels;++k) if(live[np][k][z]) {
            if ((z==T-D||z==T) && d[k]!=1) continue;
            p.choices.push_back(k);
        }
        if(!p.choices.empty()) positions.push_back(p);
    }
    // Branch on positions with the fewest choices first.
    std::sort(positions.begin(),positions.end(),[](const auto& x,const auto& y) {
        return x.choices.size()<y.choices.size();
    });
    std::vector<std::pair<int,int>> selected;
    return choose(positions,0,target,selected);
}

bool room(const List& now) {
    // If a positive power of 3 is required, every pure power of 2 lies
    // in a radius-T/2 window around that position.
    Mask dyadic, triadic, mixed;
    for(int k=0;k<levels;++k) {
        if(d[k]%3) dyadic|=now[k];
        else if(d[k]%2) triadic|=now[k];
        else mixed|=now[k];
    }
    if((dyadic|mixed).count()>=target) return true;
    for(int z=T-T/2;z<=T+T/2-D;++z)
        if(triadic[z] && ((dyadic&window[z])|mixed|triadic).count()>=target)
            return true;
    return false;
}

bool sieve(int i) {
    if(i==np) return compatible();
    for(int r=0;r<primes[i];++r) {
        const auto ends=live[i][0]&allowed[i][r][0];
        if(!ends[T-D] || !ends[T]) continue;
        Mask all;
        bool removes=false;
        for(int k=0;k<levels;++k) {
            const auto keep=live[i][k]&allowed[i][r][k];
            live[i+1][k]=keep;
            all|=keep;
            removes|=keep!=live[i][k];
        }
        if(all.count()<target || (i>=2 && !room(live[i+1]))) continue;
        if(sieve(i+1)) return true;
        // No other branch at this prime can keep more than everything.
        if(!removes) return false;
    }
    return false;
}

void prepare(int start) {
    levels=0;
    // Coordinates are stored at bit z+T-D, where z is measured
    // from the leftmost d=1 position. Thus the endpoints are T-D,T.
    for(int j=0;j<=7;++j) for(int t=1;t<=27;t*=3) {
        int divisor=(1<<j)*t;
        int left=D-T, right=T;
        if(divisor==1){left=0;right=D;}
        if(t>1){left=D-T/2;right=T/2;}
        int first=left+((-(left+start))%divisor+divisor)%divisor;
        if(first>right) continue;
        int k=levels++;
        d[k]=divisor;
        for(int i=0;i<np;++i) for(int r=0;r<primes[i];++r)
            allowed[i][r][k].set();
        live[0][k].reset();
        for(int z=first;z<=right;z+=divisor) {
            const int bit=z+T-D;
            live[0][k].set(bit);
            if(j==7 || t==27) continue;  // wildcard
            // All nonwildcard d divide N/3. A common translation
            // has already arranged that the residue at 3 is zero.
            if((1+2*(start+z)/divisor)%3==0)
                live[0][k].reset(bit);
            for(int i=1;i<np;++i) {
                int p=primes[i], bad=(2*(start+z)+divisor)%p;
                if(bad<0) bad+=p;
                allowed[i][bad][k].reset(bit);
            }
        }
    }
    for(int i=0;i<levels;++i) for(int j=0;j<levels;++j) {
        int g=std::gcd(d[i],d[j]);
        int cost=(d[i]/g%3==0 || d[j]/g%3==0)?2:1;
        distanceLimit[i][j]=T*g/cost;
    }
}
}

int main() {
    for(int i=0;i<width;++i) for(int j=0;j<width;++j)
        if(std::abs(i-j)<=T/2) window[i].set(j);
    for(D=T;D>=0;--D) for(int start=0;start<N;++start) {
        ++boxes;
        if(!start) std::cerr<<"Checking width "<<D<<"\n";
        if((2*start+1)%3==0 || (2*(start+D)+1)%3==0) continue;
        prepare(start);
        if(sieve(0)) {
            std::cout<<"Survivor D="<<D<<" start="<<start<<"\n";
            return 1;
        }
    }
    std::cout<<"No survivor. Boxes "<<boxes<<", final compatibility calls "<<leaves<<".\n";
}
