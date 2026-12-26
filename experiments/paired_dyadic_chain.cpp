// Check every binary shift of the exact totient prefix.
// Build with C++17 and GMP. See paired-dyadic-chain.md.
#include <gmpxx.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using I = int64_t;
using U = uint64_t;
using W = __int128;
constexpr I ONE = I(1) << 46;
constexpr I LIMIT = I(1) << 62;
constexpr int MAX_N = 50000000;
constexpr int LEAF = 32;

static void check(bool condition, const char *why) {
    if (!condition) throw std::runtime_error(why);
}

static I narrow(W value) {
    check(-W(std::numeric_limits<I>::max()) <= value &&
          value <= W(std::numeric_limits<I>::max()), "integer out of range");
    return static_cast<I>(value);
}

static mpz_class numerator(int n) {
    std::vector<uint32_t> phi(n + 1);
    for (int i = 0; i <= n; ++i) phi[i] = i;
    for (int p = 2; p <= n; ++p)
        if (phi[p] == static_cast<uint32_t>(p))
            for (int j = p; j <= n; j += p)
                phi[j] -= phi[j] / p;
    std::vector<unsigned char> bytes((n + 7) / 8);
    U carry = 0;
    for (int j = 0; j < n; ++j) {
        carry += phi[n - j];
        bytes[j / 8] |= static_cast<unsigned char>((carry & 1) << (j % 8));
        carry >>= 1;
    }
    mpz_class t;
    mpz_import(t.get_mpz_t(), bytes.size(), -1, 1, 0, 0, bytes.data());
    t += mpz_class(static_cast<unsigned long>(carry)) << n;
    return t;
}

struct Pair {
    I a, b;
    void add(I q, const Pair &other) {
        a = narrow(W(a) + W(q) * other.a);
        b = narrow(W(b) + W(q) * other.b);
    }
};

struct Row {
    Pair point;  // scaled approximation, fixed point
    Pair matrix; // exact row of the cumulative transformation in this leaf
    U defect;    // low bits only, unsigned wrap is intentional
    void add(I q, const Row &other) {
        point.add(q, other.point);
        matrix.add(q, other.matrix);
        defect += static_cast<U>(q) * other.defect;
    }
};

struct Matrix {
    mpz_class a, b, c, d;
};

static Matrix product(const Matrix &x, const Matrix &y) {
    return {x.a*y.a + x.b*y.c, x.a*y.b + x.b*y.d,
            x.c*y.a + x.d*y.c, x.c*y.b + x.d*y.d};
}

static mpz_class small(I value) {
    static_assert(sizeof(long) >= sizeof(I), "requires 64-bit long");
    return mpz_class(static_cast<long>(value));
}

static mpz_class mod2(const mpz_class &z, int bits) {
    mpz_class result;
    mpz_fdiv_r_2exp(result.get_mpz_t(), z.get_mpz_t(), bits);
    return result;
}

static mpz_class next_defect(const mpz_class &z, int used, int left) {
    check(mpz_divisible_2exp_p(z.get_mpz_t(), used), "bad defect");
    return mod2(z >> used, left);
}

// This rule only chooses reversible integer operations.
// The tests of parity, range and size are independent of that choice.
static double dot(const Pair &a, const Pair &b) {
    return double(a.a)*b.a + double(a.b)*b.b;
}

static void reduce(Row &x, Row &y) {
    for (int count = 0; count < 100; ++count) {
        if (dot(x.point,x.point) > dot(y.point,y.point)) std::swap(x,y);
        double norm = dot(x.point,x.point);
        check(norm > 0, "degenerate suggestion");
        double ratio = dot(x.point,y.point) / norm;
        if (std::abs(ratio) <= 0.501) return;
        check(std::abs(ratio) < 1e15, "bad quotient");
        y.add(-static_cast<I>(std::round(ratio)),x);
    }
    check(false, "too many operations");
}

struct Chain {
    Pair first{ONE << 13,0}, second{0,ONE >> 13};
    int depth = 0;
    I peak = ONE << 13;
    int location = 0;

    Matrix leaf(int size, U u, U v) {
        Row x{first,{1,0},u}, y{second,{0,1},v};
        for (int i = 0; i < size; ++i) {
            if (!(x.defect & 1)) std::swap(x,y);
            check(x.defect & 1, "both defects even");
            if (y.defect & 1) y.add(-1,x);
            x.add(1,x);
            check(!((x.defect | y.defect) & 1), "odd after step");
            x.defect >>= 1;
            y.defect >>= 1;
            reduce(x,y);
            ++depth;
            for (I *p : {&x.point.a, &x.point.b, &y.point.a, &y.point.b}) {
                if ((depth & 1) == 0) *p /= 2;
                I z = std::abs(*p);
                check(z < LIMIT, "scaled basis too large");
                if (z > peak) {
                    peak = z;
                    location = depth;
                }
            }
        }
        first = x.point;
        second = y.point;
        return {small(x.matrix.a),small(x.matrix.b),
                small(y.matrix.a),small(y.matrix.b)};
    }

    // On entry the two defects are supplied modulo 2^size.
    Matrix visit(int size, const mpz_class &u, const mpz_class &v) {
        if (size <= LEAF) return leaf(size,u.get_ui(),v.get_ui());
        int left = size/2, right = size-left;
        auto a = visit(left,mod2(u,left),mod2(v,left));
        auto v1 = next_defect(a.a*u+a.b*v,left,right);
        auto v2 = next_defect(a.c*u+a.d*v,left,right);
        auto b = visit(right,v1,v2);
        return product(b,a);
    }
};

int main(int argc, char **argv) {
    try {
        check(argc <= 2,"usage: paired_dyadic_chain [N]");
        int n = argc == 2 ? std::stoi(argv[1]) : MAX_N;
        check(n >= 1 && n <= MAX_N, "N out of range");
        mpz_class t = numerator(n);
        std::cout << "terms " << n << ", low 64 bits " << std::hex
                  << t.get_ui() << std::dec << std::endl;
        Chain chain;
        Matrix m = chain.visit(n,mod2(t,n),mod2(-1,n));
        if (n == 2000128 || n == MAX_N)
            check(chain.peak < 16510 * ONE, "peak exceeds certificate threshold");
        check(chain.depth == n, "wrong depth");
        check(abs(m.a*m.d-m.b*m.c) == (mpz_class(1)<<n), "bad final determinant");
        check(mod2(m.a*t-m.b,n) == 0 && mod2(m.c*t-m.d,n) == 0,
              "bad final residues");
        std::cout << "peak " << chain.peak << " at depth " << chain.location
                  << "\nAll basis bounds verified through " << chain.depth << '\n';
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
