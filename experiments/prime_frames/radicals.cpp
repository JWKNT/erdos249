// Enumerate the odd squarefree R in the translated triple classification.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <numeric>

int main(int argc, char **argv) {
    int e = argc == 2 ? std::atoi(argv[1]) : 23;
    if (e < 2 || e > 25) return 2;
    const int n = (1 << e) - 1;
    std::vector<int> phi(n+1);
    std::iota(phi.begin(), phi.end(), 0);
    std::vector<bool> squarefree(n+1, true), prime(2*n+2, true);
    for (int p=2; p<=2*n+1; ++p) if (prime[p]) {
        for (int j=2*p; j<=2*n+1; j+=p) prime[j] = false;
        for (int j=p; j<=n; j+=p) phi[j] -= phi[j]/p;
        if (p<=n/p)
            for (int j=p*p; j<=n; j+=p*p) squarefree[j]=false;
    }
    std::cout << "R\tphi_R\tdefect\tp\trad_A\trad_B\n";
    for (int r=1; r<=n; r+=2) {
        int g=2*phi[r]-r;
        if (!squarefree[r] || g<=0 || r%g) continue;
        int p = 1+2*(r/g);
        if (prime[p] && r%p && p%4==3)
            std::cout << r << '\t' << phi[r] << '\t' << g << '\t'
                      << p << '\t' << 2*p << '\t' << std::int64_t(p)*r << '\n';
    }
}
