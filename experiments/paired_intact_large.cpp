// Integer scan for paired-intact-large.md. Use paired_intact_large.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif

using Int = int64_t;
using Word = __uint128_t;
constexpr Int X = Int(1)<<33, T = 3*7318624276LL-3;
constexpr int H = 471756, N = 382, G = 56448;
constexpr int COUNT = 1183068, M = 34, L = 27, TOP = 88;
constexpr Word UNIT = Word(1)<<TOP, MASK = UNIT-1;
using Wide = __int128_t;
constexpr Int SCALE=Int(1)<<47;
constexpr int GRID=1<<15;
std::vector<int> primes;

std::string decimal(Word n) {
    if (n < 10) return std::to_string(unsigned(n));
    return decimal(n/10)+char('0'+n%10);
}
Word distance(Word v) { return std::min(v & MASK, (-v) & MASK); }

struct Minimum {
    Word value = UNIT;
    int row = -1, offset = -1, ref = -1;
    void test(Word v, int r, int t, int i) {
        if (v < value) { value=v; row=r; offset=t; ref=i; }
    }
    void print() const {
        std::cout << decimal(value) << " " << row << " " << offset << " " << ref << "\n";
    }
};
Minimum point, single;

// Since 6 divides G, V(x+G)-V(x) has smooth contribution G F_P(x).
// It cancels in every step difference. Keep just the negated totient gap.
std::vector<Int> gap(Int first, int count) {
    int size=count+G+TOP+1;
    assert(first+size+2 < 3*X);
    std::vector<Int> v(size), rem(size);
    for (int i=0; i<size; ++i) v[i]=rem[i]=first+i;
    for (Int p: primes) {
        if (p*p >= first+size) break;
        for (int j=(p-first%p)%p; j<size; j+=p) {
            v[j]-=v[j]/p;
            do { rem[j]/=p; } while (rem[j]%p == 0);
        }
    }
    for (int j=0; j<size; ++j)
        if (rem[j]>1) v[j]-=v[j]/rem[j];
    for (int j=0; j<size-G; ++j) v[j]-=v[j+G];
    return v;
}

struct Phase {
    Word full;
    uint64_t cut[2];
    Phase operator-(Phase b) const {
        return {full-b.full, {cut[0]-b.cut[0],cut[1]-b.cut[1]}};
    }
    Word finite(int k) const { return Word(cut[k])<<(TOP-(k?M:L)); }
};

// Keep only the needed low bits after sliding. Unsigned wrap is exact.
void columns(Phase* z, int ell, int count) {
    auto d=gap(T+Int(ell)*H,count);
    Phase p{};
    for (int j=1; j<=TOP; ++j) {
        p.full=2*p.full+d[j];
        if (j<=L) p.cut[0]=2*p.cut[0]+d[j];
        if (j<=M) p.cut[1]=2*p.cut[1]+d[j];
    }
    for (int j=0; j<count; ++j) {
        z[j]=p;
        if (j%12 == 0 && ell*H+j <= (4*N-1)*H+COUNT-12)
        {
            single.test(distance(p.full), ell, j, 0);
            if (distance(p.full) <= (Word(14)<<(TOP-28))+6*X)
                std::cout << "test " << ell << " " << j << "\n";
        }
        p.full=2*p.full+d[j+TOP+1];
        p.cut[0]=2*p.cut[0]+d[j+L+1];
        p.cut[1]=2*p.cut[1]+d[j+M+1];
    }
}

struct Vec {
    Int c=0, s=0;
    Wide dot(Vec b) const { return Wide(c)*b.c+Wide(s)*b.s; }
    Vec times(Vec b) const {
        return {Int((Wide(c)*b.c-Wide(s)*b.s)/SCALE),
                Int((Wide(s)*b.c+Wide(c)*b.s)/SCALE)};
    }
    void add(Word phase);
};
Vec roots[3][GRID];
void Vec::add(Word phase) {
    uint64_t j=(phase & MASK)>>(TOP-45);
    Vec v=roots[0][j>>30].times(roots[1][(j>>15)%GRID]).times(roots[2][j%GRID]);
    c+=v.c;
    s+=v.s;
}
struct RowSum { Vec actual, omitted; };

Wide mag(Wide x) { return x<0?-x:x; }

void report(const std::vector<Phase>& refs, const std::vector<RowSum>& rows, int k) {
    constexpr Wide DEN=Wide(N)*SCALE*SCALE;
    Wide upper=0, lower=DEN*N, square_gap=2*DEN*N;
    Wide min_gap[2]={2*DEN,2*DEN};
    int smaller=0, reversed[2]={}, common=0;
    int positive[2]={}, negative[2]={}, joint=0, first=-1;
    for (int t=0; t<COUNT; ++t) {
        auto a=rows[t].actual, b=rows[t].omitted;
        upper=std::max(upper,a.dot(a));
        lower=std::min(lower,b.dot(b));
        square_gap=std::min(square_gap,mag(a.dot(a)-b.dot(b)));
        Wide norm_sum=mag(a.c)+mag(a.s)+mag(b.c)+mag(b.s);
        Wide ceiling=(norm_sum*N*SCALE+999999999)/1000000000;
        assert(mag(a.dot(a)-b.dot(b)) > 15*ceiling);
        smaller+=a.dot(a)>b.dot(b);
        bool both=true, both_reverse=true;
        for (int i=0; i<2; ++i) {
            auto v=refs[t+i*H];
            Vec u, w;
            u.add(v.finite(1));
            w.add(v.finite(1)-v.full);
            Wide delta=b.dot(w)-a.dot(u);
            min_gap[i]=std::min(min_gap[i],mag(delta));
            reversed[i]+=delta<0;
            both_reverse=both_reverse && delta<0;
            bool good=delta > DEN*50001/1000000;
            positive[i]+=good;
            negative[i]+=delta < -(DEN*50001/1000000);
            both=both && good;
        }
        common+=both_reverse;
        joint+=both;
        if (both && first<0) first=t;
    }
    std::cout << (k?M:L) << " " << decimal(upper) << " " << decimal(lower)
              << " " << decimal(square_gap) << " " << decimal(min_gap[0])
              << " " << decimal(min_gap[1]) << " " << positive[0] << " "
              << positive[1] << " " << negative[0] << " " << negative[1]
              << " " << joint << " " << first << " " << smaller << " "
              << reversed[0] << " " << reversed[1] << " " << common << "\n";
}

int main() {
    for (auto &level: roots)
        for (Vec &v: level) {
            std::cin >> v.c >> v.s;
            assert(std::cin && mag(v.c)<=SCALE && mag(v.s)<=SCALE);
        }
    for (Int p=2; p*p<=3*X; ++p) {
        bool prime=true;
        for (Int q: primes) {
            if (q*q>p) break;
            if (p%q==0) { prime=false; break; }
        }
        if (prime) primes.push_back(p);
    }
    std::vector<Phase> refs(COUNT+2*H);
    columns(refs.data(),0,COUNT+2*H);
    for (int t=0; t<COUNT+H; ++t) refs[t]=refs[t+H]-refs[t];

    std::vector<RowSum> sums[2];
    for (auto &s: sums) s.resize(COUNT);
    std::vector<Phase> data(4*H);
    static_assert(COUNT+H<=4*H);
    columns(data.data(),2*N,2*H);
    for (int r=N; r<2*N; ++r) {
        columns(data.data()+2*H,2*r+2,2*H);
        for (int t=0; t<COUNT; ++t) {
            Phase v=data[t+H]-data[t];
            for (int i=0; i<2; ++i)
                point.test(distance(v.full-refs[t+i*H].full),r,t,i);
            for (int k=0; k<2; ++k) {
                auto &row=sums[k][t];
                row.actual.add(v.finite(k));
                row.omitted.add(v.finite(k)-v.full);
            }
        }
        std::copy(data.begin()+2*H,data.end(),data.begin());
    }
    point.print();
    single.print();
    for (int k=0; k<2; ++k) report(refs,sums[k],k);
}
