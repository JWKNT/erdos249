// Stream native uint32_t totients for the short-block checks.
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

int main() {
    constexpr unsigned limit = (1u << 26) + 2 * 720 + 64;
    std::vector<std::uint32_t> phi(limit + 1);
    std::iota(phi.begin(), phi.end(), 0u);
    for (unsigned p = 2; p <= limit; ++p)
        if (phi[p] == p)
            for (unsigned n = p; n <= limit; n += p)
                phi[n] -= phi[n] / p;
    return std::fwrite(phi.data(), sizeof(phi[0]), phi.size(), stdout) != phi.size();
}
