"""Integer checks for the middle-bit estimates, independent of limiting claims."""

from itertools import combinations
from math import gcd, prod

from paired_disjoint import PI, value
from paired_power import phi


def check_coefficients():
    checks = 0
    for a in (1, 2, 5, 6, 8, 11, 15, 22, 35, 77):
        smooth = a
        for p in (2, 3, 5, 7):
            if a % p == 0:
                smooth -= smooth // p
        columns = [(a, 0), (0, phi(a)), (smooth, -phi(a))]
        for (x, y), (z, w) in combinations(columns, 2):
            assert 1 <= abs(x*w-y*z) <= a*a
        for primes in combinations((13, 17, 19, 23, 29, 31), 3):
            n = a * prod(primes)
            x, y = prod(primes), prod(p-1 for p in primes)
            computed = [u*x + v*y for u, v in columns]
            assert computed == [n, phi(n), value(n) + int(gcd(a, PI) == 1)]
            checks += 1
    print("input, totient and full-divisor columns", checks)


def check_walsh():
    # Pairing the two halves cancels every even Fourier frequency.
    count = 0
    for j in range(1, 11):
        half = 1 << (j-1)
        for taps in range(half, 2*half):
            for x in range(half):
                assert ((x & taps).bit_count() + 1 ==
                        ((x + half) & taps).bit_count())
                count += 1
    print("half-period pairs", count)


if __name__ == "__main__":
    check_coefficients()
    check_walsh()
