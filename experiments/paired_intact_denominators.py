"""Exact finite checks for paired-intact-denominators.md."""

from fractions import Fraction
from itertools import product
from math import gcd, prod


def primes_through(n):
    sieve = bytearray([1]) * (n + 1)
    for p in range(2, n + 1):
        if sieve[p]:
            yield p
            for t in range(p * p, n + 1, p):
                sieve[t] = 0


def zero_mass(k):
    """Probability of A_k = 0 using the forced states at primes above k/2."""
    primes = list(primes_through(k))
    small = [p for p in primes if 2 * p <= k]
    large = primes[len(small):]
    tail = sum(1 - p for p in large)
    counts = {}
    for j in range(1, k + 1):
        if j in large:
            continue
        factors = tuple(p for p in small if j % p == 0)
        counts[factors] = counts.get(factors, 0) + 1
    weight = 0
    for states in product(range(3), repeat=len(small)):
        numerators = {p: (p * (1 - p), -(p - 1)**2, p - 1)[s]
                      for p, s in zip(small, states)}
        score = tail * prod(small)
        for factors, count in counts.items():
            score += count * (prod(small) // prod(factors)) * prod(numerators[p] for p in factors)
        if score == 0:
            weight += prod(p - 1 for p, s in zip(small, states) if s == 1)
    return Fraction(weight, prod(p + 1 for p in primes))


def check_constant():
    probabilities = {k: z for k in range(1, 47) if (z := zero_mass(k))}
    assert probabilities == {2: Fraction(1, 3), 4: Fraction(1, 12)}
    loss = sum(z * (Fraction(1, k**2) - Fraction(1, (k + 1)**2))
               for k, z in probabilities.items())
    assert loss == Fraction(2081, 43200)
    primes = set(primes_through(50000))
    factor = 1
    for k in range(1, 50001):
        if k in primes:
            factor *= k + 1
        if k % 2 == 0 and k // 2 in primes:
            factor //= k // 2 + 1
        if k >= 47:
            assert factor >= 3_000_000_000
    tail = Fraction(1, 47**2 * 3_000_000_000) + Fraction(2, 50000**3)
    pi_low = Fraction(3141592653589793, 10**15)
    pi_high = pi_low + Fraction(1, 10**15)
    assert Fraction(".289321232651") < 3 * (1 - loss - tail) / pi_high**2
    assert 3 * (1 - loss) / pi_low**2 < Fraction(".289321232653")
    print("Exact zero probabilities through 46 and constant enclosure passed.")


def check_support():
    # Use the exact period of the complementary divisor independently of
    # inclusion-exclusion. Small shifts test the divisibility criterion.
    tested = 0
    for modulus in (6, 30, 210):
        terms = []
        for d in range(2, 10):
            phi = sum(gcd(i, d) == 1 for i in range(1, d + 1))
            numerator = sum(2**(d * (modulus - r)) for r in range(1, modulus)
                            if gcd(r, modulus) == 1)
            terms.append(phi * (Fraction(numerator, 2**(d * modulus) - 1)
                                - Fraction(1, 2**d)))
        for shifts in ((4, 6, 9), (8, 10, 21), (2, 2, 2)):
            steps = [s * modulus for s in shifts]
            multiplier = 2**10 * prod(2**a - 1 for a in steps)
            for signs in product((0, 1, -1), repeat=len(terms)):
                value = multiplier * sum(t * s for t, s in zip(terms, signs))
                exact = all(any(a % (d * modulus) == 0 for a in steps)
                            for d, s in enumerate(signs, 2) if s)
                assert (value.denominator == 1) == exact
                tested += 1
    print(f"Divisibility test passed on {tested} signed finite supports.")


if __name__ == "__main__":
    check_constant()
    check_support()
