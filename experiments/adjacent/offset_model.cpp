// clang++ -O3 -std=c++17 offset_model.cpp -o /tmp/offset_model
// /tmp/offset_model > offset_model.tsv
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Count = std::int64_t;
using Real = long double;
constexpr int low = 14, high = 24, pool = high + 1;
constexpr int horizon = 26, cutoff = 7000, draws = 300000;
constexpr std::uint64_t seed = 249;
constexpr int limit = 27*(1<<high)/10;
constexpr Real unit = 1.0L / (1 << (high+4));

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct Stats {
    Real sum = 0, squares = 0;
    void add(Real x) { sum += x; squares += x*x; }
    Real mean() const { return sum/draws; }
    Real se() const {
        return std::sqrt(std::max(0.0L, squares/draws - mean()*mean())/(draws-1));
    }
};

struct Row {
    Count centers = 0, tied = 0, observed = 0;
    std::array<Count,high+1> first{};
    Real linearFactor = 0, degreeBound = 0, varianceEstimate = 0;
    Stats prediction, uniform;
};
std::array<std::array<Row,3>,pool+1> rows;
std::array<Stats,3> kernel;
std::vector<bool> prime(limit+1,true);
std::vector<int> divisors;

// Exact backwards labels only. No forward sums or measured edge counts are used.
void sieve() {
    prime[0]=prime[1]=false;
    for (int p=2; p*p<=limit; ++p) if (prime[p])
        for (int k=p*p; k<=limit; k+=p) prime[k]=false;
    for (int p=2; p*p<=limit; ++p) if (prime[p]) divisors.push_back(p);
    // Integer check for the tail bound in offset_model.md.
    Count upper=0;
    for (Count p=cutoff+1; p<=1000000; ++p) if (prime[p])
        upper += (1000000000000000LL-1)/(p*(p-2))+1;
    require(upper==14432026292LL, "prime reciprocal check");
}
int phi(int n) {
    int answer=n;
    for (int p : divisors) {
        if (p*p>n) break;
        if (n%p) continue;
        answer-=answer/p;
        do { n/=p; } while (n%p==0);
    }
    return n>1 ? answer-answer/n : answer;
}
Count choose2(Count n) { return n*(n-1)/2; }
void labels(int d) {
    int y=1<<d, mask=y-1;
    std::array<std::vector<int>,3> values;
    for (int p=(12*y+4)/5+1; p<27*y/10; ++p) {
        if (!prime[p] || !prime[(p+1)/2]) continue;
        require(p%12==1, "center class");
        int r=0;
        for (int i=p-d; i<p; ++i) r=(2*r+phi(i)/2)&mask;
        values[0].push_back(r);
        values[1].push_back((2*r+(p-1)/2)&mask);
        values[2].push_back((4*r+5*(p-1)/4)&mask);
    }
    for (int slot=0; slot<3; ++slot) {
        auto& row=rows[d][slot];
        row.centers=values[slot].size();
        Count equal=choose2(row.centers);
        for (int m=1; m<=d; ++m) {
            auto a=values[slot];
            for (int& r:a) r&=(1<<m)-1;
            std::sort(a.begin(),a.end());
            Count next=0, largest=0;
            for (size_t i=0,j; i<a.size(); i=j) {
                j=i+1;
                while (j<a.size() && a[j]==a[i]) ++j;
                next+=choose2(j-i);
                largest=std::max(largest,Count(j-i));
            }
            row.first[m]=equal-next;
            int scaled=std::min(16*int(std::sqrt(y)),1<<m);
            if (row.first[m]) row.degreeBound+=2.0L*scaled*unit*(1<<(high-d))*largest;
            equal=next;
        }
        row.tied=equal;
        if (slot!=2) require(row.first[1]==0, "even label");
        auto& total=rows[pool][slot];
        total.centers+=row.centers;
        total.tied+=equal;
        for (int m=1; m<=d; ++m) total.first[m]+=row.first[m];
    }
}

// Use the engine's specified 64-bit outputs with unbiased rejection.
// At each odd prime p, allowed first hits in the forward tail are 1,...,p-2.
struct Factor {
    int p;
    std::uint64_t n, reject;
    Real value;
    explicit Factor(int p) : p(p), n(p-2), reject((-n)%n), value(1-1.0L/p) {}
};
std::mt19937_64 generator(seed);
std::vector<Factor> factors;
Real drawZ() {
    std::array<Real,horizon+1> f;
    for (int h=1; h<=horizon; ++h) f[h]=(h&1) ? 1.0L : 0.5L;
    for (const auto& factor:factors) {
        std::uint64_t x;
        do { x=generator(); } while (x<factor.reject);
        for (int h=1+int(x%factor.n); h<=horizon; h+=factor.p)
            f[h]*=factor.value;
    }
    Real z=0;
    for (int h=horizon; h>=1; --h) z=(z+f[h])/2;
    return z;
}
std::array<Real,3> multipliers(Real z) {
    return {(5+2*z)/16,(1+2*z)/8,z/2};
}

// Integral of (s-x)_+ over -t <= s <= t.
Real hinge(Real x,Real t) {
    if (x>=t) return 0;
    if (x<=-t) return -2*t*x;
    return (t-x)*(t-x)/2;
}

struct Term {
    int index;
    Real count, flat;
};
std::array<std::array<std::vector<Term>,3>,pool> terms;
std::vector<Real> thresholds;
void prepare() {
    for (int p=3;p<cutoff;++p) if (prime[p]) factors.emplace_back(p);
    std::map<int,int> index;
    for (int d=low; d<=high; ++d) {
        int cap=static_cast<int>(std::sqrt(1<<d));
        require(cap*cap<=(1<<d) && (cap+1)*(cap+1)>(1<<d), "square root");
        for (int m=1; m<=d; ++m) {
            int key=std::min(16*cap,1<<m) << (high-d);
            int id;
            if (!index.count(key)) {
                index[key]=static_cast<int>(thresholds.size());
                thresholds.push_back(key*unit);
            }
            id=index.at(key);
            for (int slot=0; slot<3; ++slot) {
                auto& row=rows[d][slot];
                int fixed=(slot!=2);
                Real flat=m>fixed ? std::ldexp(Real(choose2(row.centers)),fixed-m) : 0;
                Real c=row.first[m];
                terms[d][slot].push_back({id,c,flat});
                row.linearFactor+=2*key*unit*c;
                rows[pool][slot].linearFactor+=2*key*unit*c;
            }
        }
    }
}

void simulate() {
    std::vector<Real> chance(thresholds.size());
    for (int draw=0; draw<draws; ++draw) {
        auto left=multipliers(drawZ());
        auto right=multipliers(drawZ());
        for (int slot=0; slot<3; ++slot) {
            Real x=std::min(left[slot],right[slot]), y=std::max(left[slot],right[slot]);
            Real d0=2.4L*y-2.7L*x, d1=2.4L*(y-x), d2=2.7L*(y-x), d3=2.7L*y-2.4L*x;
            Real area=0.09L*x*y;
            kernel[slot].add(std::max(0.0L,-d0)/area);
            for (size_t i=0; i<thresholds.size(); ++i) {
                Real t=thresholds[i];
                Real p=(hinge(d0,t)-hinge(d1,t)-hinge(d2,t)+hinge(d3,t))/area;
                require(p>=-1e-12L && p<=1+1e-12L, "interval integral");
                chance[i]=std::clamp(p,0.0L,1.0L);
            }
            Real total=0,flatTotal=0;
            for (int d=low; d<=high; ++d) {
                Real expected=0,flat=0;
                for (const auto& term:terms[d][slot]) {
                    expected+=term.count*chance[term.index];
                    flat+=term.flat*chance[term.index];
                }
                rows[d][slot].prediction.add(expected);
                rows[d][slot].uniform.add(flat);
                total+=expected;
                flatTotal+=flat;
            }
            rows[pool][slot].prediction.add(total);
            rows[pool][slot].uniform.add(flatTotal);
        }
    }
    require(generator()==14339264474611353884ULL, "seed or draw order changed");

    // The variance bound is for the synthetic model with independent centers.
    // Only the unknown mean in that bound is estimated by Monte Carlo.
    constexpr int densityBound[]={11,27,25};
    for (int d=low; d<=high; ++d) for (int slot=0;slot<3;++slot) {
        auto& r=rows[d][slot];
        r.varianceEstimate=r.prediction.mean()*(1+2*densityBound[slot]*r.degreeBound);
        rows[pool][slot].varianceEstimate+=r.varianceEstimate;
    }
}

// Only now read the observations from the previous scan.
void readObserved() {
    std::ifstream scan("affine_matches.tsv");
    std::string line;
    require(bool(std::getline(scan,line)) && line.find("d\toffset\tcenters\tedges\t")==0, "missing scan or wrong header");
    for (int d=low; d<=high; ++d) for (int slot=0; slot<3; ++slot) {
        require(bool(std::getline(scan,line)), "short scan");
        std::istringstream in(line);
        int exponent,offset;
        Count centers,observed;
        require(bool(in>>exponent>>offset>>centers>>observed), "bad data row");
        require(exponent==d && offset==slot-1 && centers==rows[d][slot].centers, "scan mismatch");
        rows[d][slot].observed=observed;
        rows[pool][slot].observed+=observed;
    }
    require(!std::getline(scan,line), "unexpected rows");
}
void report() {
    std::cout<<"d\toffset\tcenters\ttied\tobserved\tpredicted\tmc_se\tsd_bound_est\tlinear\tuniform\tl2_squared\tl2_mc_se\tfirst_by_m\n"
             <<std::fixed<<std::setprecision(5);
    for (int d=low; d<=pool; ++d) for (int slot=0; slot<3; ++slot) {
        auto& r=rows[d][slot];
        auto& k=kernel[slot];
        std::cout<<(d==pool?"all":std::to_string(d))<<'\t'<<slot-1<<'\t'<<r.centers<<'\t'<<r.tied<<'\t'<<r.observed
                 <<'\t'<<r.prediction.mean()<<'\t'<<r.prediction.se()<<'\t'<<std::sqrt(r.varianceEstimate)<<'\t'<<r.linearFactor*k.mean()
                 <<'\t'<<r.uniform.mean()<<'\t'<<k.mean()<<'\t'<<k.se()<<'\t';
        for (int m=1; m<=std::min(d,high); ++m) std::cout<<(m==1?"":",")<<r.first[m];
        std::cout<<'\n';
    }
}
}
int main() {
    sieve();
    for (int d=low; d<=high; ++d) labels(d);
    prepare();
    simulate();
    readObserved();
    report();
}
