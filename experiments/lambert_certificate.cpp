// Exact rational exclusion for sum phi(n)*2^(-n) via a folded Lambert sum.
// Build and run instructions and proof are in lambert-certificate.md.
#include <gmpxx.h>
#include <openssl/sha.h>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Z = mpz_class;
using std::uint32_t;
using std::uint64_t;
static_assert(std::numeric_limits<unsigned long>::digits >= 64,
              "This program needs 64-bit unsigned long");

static void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

static unsigned length(const Z& x) {
    return mpz_sizeinbase(x.get_mpz_t(), 2);
}

static std::string digest(const Z& z) {
    require(z > 0, "digest needs a positive integer");
    std::vector<unsigned char> bytes((length(z) + 7) / 8);
    size_t n;
    mpz_export(bytes.data(), &n, 1, 1, 1, 0, z.get_mpz_t());
    unsigned char hash[SHA256_DIGEST_LENGTH];
    require(n == bytes.size() && SHA256(bytes.data(), n, hash),
            "could not hash integer");
    const char* hex = "0123456789abcdef";
    std::string result;
    for (auto c : hash) {
        result.push_back(hex[c >> 4]);
        result.push_back(hex[c & 15]);
    }
    return result;
}

// Index d/2 stores mu(d) for odd d. Fold mu(2d) into the even
// coefficients of the series for d. There are no terms from 4 | d.
static Z prefix(uint32_t n) {
    const uint32_t size = (n + 1) / 2;
    std::vector<std::int8_t> mu(size, 1);
    {
        std::vector<bool> composite(size);
        for (uint32_t p = 3; p <= n; p += 2) {
            if (composite[p / 2]) continue;
            for (uint32_t i = p / 2; i < size; i += p) {
                composite[i] = true; // Includes p itself, already processed.
                mu[i] = -mu[i];
            }
            if (p <= n / p)
                for (uint32_t i = (p * p) / 2; i < size; i += p * p)
                    mu[i] = 0;
        }
    }
    // Bucket additions and subtractions use arithmetic modulo 2^64.
    // The complete, nonnegative sum in each bucket is below n*2^32.
    std::vector<uint64_t> buckets((n + 31) / 32);
    for (uint32_t d = 1; d <= n; d += 2) {
        const int sign = mu[d / 2];
        if (sign == 0) continue;
        const uint64_t mask = sign < 0 ? UINT64_MAX : 0;
        uint32_t j = 1;
        for (uint32_t k = d; k <= n; k += d, ++j) {
            const uint32_t pos = n - k;
            const uint64_t w = (j & 1) ? j : j / 2;
            buckets[pos / 32] += ((w ^ mask) - mask) << (pos % 32);
        }
    }
    std::vector<std::int8_t>().swap(mu);
    std::vector<uint32_t> words(buckets.size() + 1);
    uint64_t carry = 0;
    for (size_t i = 0; i < buckets.size(); ++i) {
        require(buckets[i] < (uint64_t(n) << 32), "invalid bucket");
        uint64_t total = buckets[i] + carry;
        words[i] = static_cast<uint32_t>(total);
        carry = total >> 32;
    }
    words.back() = static_cast<uint32_t>(carry);
    Z t;
    mpz_import(t.get_mpz_t(), words.size(), -1, sizeof(uint32_t), 0, 0,
               words.data());
    return t;
}

// A matrix denotes the positive-remainder transformation
// (x,y) -> (a*x-b*y, d*y-c*x). Products keep this sign convention.
struct Matrix {
    Z a = 1, b = 0, c = 0, d = 1;
};

static Matrix compose(const Matrix& p, const Matrix& m) {
    return {p.a*m.a + p.b*m.c, p.a*m.b + p.b*m.d,
            p.c*m.a + p.d*m.c, p.c*m.b + p.d*m.d};
}

static Matrix small(unsigned long x, unsigned long y, unsigned stop) {
    unsigned long a = 1, b = 0, c = 0, d = 1;
    while (x != y && (std::max(x, y) >> stop)) {
        // The inverse sends the positive residuals to the original
        // inputs. Thus its four nonnegative entries fit in one word.
        if (x > y) {
            unsigned long q = (x - 1) / y;
            x -= q*y;
            a += q*c;
            b += q*d;
        } else {
            unsigned long q = (y - 1) / x;
            y -= q*x;
            c += q*a;
            d += q*b;
        }
    }
    return {Z(a), Z(b), Z(c), Z(d)};
}

// Search for a determinant-one pair of enclosing fractions. Each block
// proposes several mediant steps from the leading bits. Check both
// exact signs and progress before accepting. Otherwise do one exact step.
static Matrix reduce(Z x, Z y, unsigned stop) {
    const unsigned initial = std::max(length(x), length(y));
    if (initial <= stop || x == y) return {};
    if (initial <= 63) return small(x.get_ui(), y.get_ui(), stop);
    Matrix m;
    for (;;) {
        unsigned n = std::max(length(x), length(y));
        if (n <= stop || x == y) return m;
        if (n <= 63)
            return compose(small(x.get_ui(), y.get_ui(), stop), m);
        const unsigned drop = std::min(n - stop, (n - 32) / 4);
        const unsigned keep = 2*drop + 32;
        Z high_x = x >> (n - keep), high_y = y >> (n - keep);
        if (high_x != 0 && high_y != 0 && high_x != high_y) {
            Matrix p = reduce(std::move(high_x), std::move(high_y), keep - drop);
            Z u = p.a*x - p.b*y;
            Z v = p.d*y - p.c*x;
            if (u > 0 && v > 0 && std::max(u, v) < std::max(x, y)) {
                x.swap(u);
                y.swap(v);
                m = compose(p, m);
                continue;
            }
        }
        if (x > y) {
            Z q = (x - 1) / y;
            x -= q*y;
            m.a += q*m.c;
            m.b += q*m.d;
        } else {
            Z q = (y - 1) / x;
            y -= q*x;
            m.c += q*m.a;
            m.d += q*m.b;
        }
    }
}

struct Bracket {
    Z p, q, r, s; // p/q < S < r/s
};

static Bracket search(const Z& t, unsigned n, unsigned bits) {
    Z x = t;
    mpz_clrbit(x.get_mpz_t(), n);
    Z y = Z(1) << (n+1);
    y -= t;
    require(x > 0 && y > 0, "prefix outside (1,2)");
    Matrix m = reduce(std::move(x), std::move(y), n - bits - 16);
    return {m.a + 2*m.b, m.a + m.b, m.c + 2*m.d, m.c + m.d};
}

// Proof depends only on the exact prefix and these integer checks.
struct Bounds {
    unsigned exponent, separation;
};

static Bounds verify(const Z& t, unsigned n, unsigned bits, const Bracket& w) {
    require(w.q > 0 && w.s > 0, "nonpositive denominator");
    require(w.q*w.r - w.p*w.s == 1, "determinant is not one");
    const Z lo = w.q*t - (w.p << n);
    const Z hi = (w.r << n) - w.s*(t+n+2);
    require(lo > 0 && hi > 0, "bracket does not cover the prefix interval");
    const unsigned exponent = length(w.q+w.s-1) - 1;
    require(exponent >= bits && (Z(1) << exponent) < w.q + w.s,
            "denominator limit not reached");
    const Z& gap = std::min(lo, hi);
    require(length(gap) <= n, "unexpectedly large endpoint gap");
    const unsigned separation = n + 1 - length(gap);
    require(gap >= (Z(1) << (n - separation)), "endpoint gap too small");
    return {exponent, separation};
}

// Optional applications of the certificate to the ranges in binary-factor.md.
static void check_ranges(Bounds b, unsigned first, unsigned bounded,
                         unsigned full, unsigned logarithmic) {
    auto h = [](unsigned k) {
        unsigned a = 0;
        for (--k; k; k >>= 1) ++a;
        return a;
    };
    auto check = [&](unsigned end, uint64_t slope, uint64_t extra) {
        uint64_t x = first;
        require(first >= 32 && first <= end, "bad range");
        require(slope*end + extra <= b.exponent, "multiplier too large");
        require(4*x*x*x > slope && x*x*x*x >= b.separation + slope*x + extra,
                "insufficient separation");
    };
    require(2*bounded + 1 + 10*h(bounded) <= b.exponent, "bounded multiplier");
    // The propagated error in Section 3 uses 5*K, separately from
    // the multiplier exponent just checked.
    uint64_t x = first;
    require(first <= bounded && x*x*x*x >= b.separation + 5*x,
            "bounded error");
    check(full, 21*h(full) + 4, 0);
    check(logarithmic, 7*h(logarithmic) + 4, 56*h(logarithmic)*h(logarithmic));
    std::cout << "Verified binary-factor ranges from " << first
              << " through " << bounded << ", " << full << ", "
              << logarithmic << " respectively.\n";
}

int main(int argc, char** argv) try {
    require(argc <= 2, "usage: lambert_certificate [bits]");
    const std::string arg = argc == 2 ? argv[1] : "50000000";
    require(!arg.empty() && arg.find_first_not_of("0123456789") == std::string::npos,
            "expected decimal bit count");
    const unsigned long goal = std::stoul(arg);
    require(32 <= goal && goal <= 50000000, "supported range: 32 to 50000000");
    const unsigned bits = goal, n = 2*bits + 128;
    const Z t = prefix(n);
    require(length(t) == n + 1, "prefix outside (1,2)");
    std::cout << "terms = " << n << "\n";
    auto report = [](const char* name, const Z& z) {
        std::cout << name << " | " << length(z) << " bits | SHA-256 "
                  << digest(z) << std::endl;
    };
    report("prefix numerator", t);
    const Bracket w = search(t, n, bits);
    const Bounds b = verify(t, n, bits, w);
    report("p", w.p);
    report("q", w.q);
    report("r", w.r);
    report("s", w.s);
    std::cout << "Verified p/q < S < r/s with q*r - p*s = 1.\n"
              << "Verified |j*S-i| > 2^(-" << b.separation
              << ") for all integers i and 1 <= j <= 2^" << b.exponent << ".\n"
              << "If S is rational its positive denominator exceeds 2^"
              << b.exponent << ".\n";
    if (bits == 1000000) check_ranges(b, 32, 84, 84, 84);
    if (bits == 50000000) check_ranges(b, 85, 24999886, 131072, 364816);
} catch (const std::exception& e) {
    std::cerr << "No certificate: " << e.what() << '\n';
    return 1;
}
