"""Enclose the limiting support fraction at normalized real cost 1/2.

All rounding is directed. No floating point arithmetic is used.
"""
from fractions import Fraction
from math import isqrt, prod

SCALE = 10**15
PRIMES = (2, 3, 5, 7, 11, 13)
PERIOD = prod(PRIMES)
TERMS = 48


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def mean_factor():
    # Bound zeta(2) by summation and the integral test.
    n = 32768
    total = sum(SCALE // (i * i) for i in range(1, n + 1))
    lower = Fraction(total, SCALE) + Fraction(1, n + 1)
    upper = Fraction(total + n, SCALE) + Fraction(1, n)
    factor = prod(Fraction(p * p - 1, p * p) for p in PRIMES)
    return 1 / (upper * factor), 1 / (lower * factor)


def tail_bounds():
    # d[i] = PERIOD times the restricted totient ratio.
    d = [PERIOD] * PERIOD
    for p in PRIMES:
        for i in range(0, PERIOD, p):
            d[i] -= d[i] // p
    a, b = mean_factor()
    denom = PERIOD << TERMS
    for i in range(PERIOD):
        word = 0
        for j in range(1, TERMS + 1):
            word = 2 * word + d[(i + j) % PERIOD]
        yield (floor(SCALE * a * word / denom),
               ceil(SCALE * b * (word + PERIOD) / denom))


def measure(bounds, t):
    """Lower energy, upper mass, upper excess over the threshold."""
    energy = mass = excess = 0
    for g_min, g_max in bounds:
        # Cutoffs for the spatial variable, rounded outwards.
        high = min(3*SCALE, max(2*SCALE, -((-2*t*SCALE) // g_min)))
        low = min(3*SCALE, max(2*SCALE, (2*t*SCALE) // g_max))
        energy += g_min * (9*SCALE**2 - high**2)
        mass += 3*SCALE - low
        # Integrate the upper envelope starting at the true optimum.
        # Rounding the cutoff down includes a negative sliver.
        # Allow one scaled unit of excess per cell.
        excess += (g_max * (9*SCALE**2 - low**2)
                   - 4*t*SCALE*(3*SCALE - low) + 4*SCALE**2)
    return (Fraction(energy, 4*SCALE**3*PERIOD),
            Fraction(mass, SCALE*PERIOD),
            Fraction(excess, 4*SCALE**3*PERIOD))


def variance_bound():
    cutoff = 1000
    # Beyond the cutoff use (p-1)/(p^2-1)^2 < 1/p^3.
    a = Fraction(1, 2*cutoff**2)
    for p in range(PRIMES[-1] + 1, cutoff + 1):
        if all(p % i for i in range(2, isqrt(p) + 1)):
            a += Fraction(p-1, (p*p-1)**2)
    second = prod(1 - Fraction(2, p*p) + Fraction(1, p**3)
                  for p in PRIMES)
    weight = Fraction(1, 3) + Fraction(2, 3 * 2**PRIMES[-1])
    return weight * second * a / (1-a)


def main():
    threshold = Fraction(714020, 10**6)
    t = threshold * SCALE
    assert t.denominator == 1
    energy, mass, excess = measure(tail_bounds(), int(t))
    variance = variance_bound()
    loss = Fraction(27, 8) * variance / threshold
    lower = (Fraction(1, 2) - excess - loss) / threshold
    for name, value, rounded in [
        ("energy >=", energy, floor), ("mass <=", mass, ceil),
        ("excess <=", excess, ceil), ("variance <=", variance, ceil),
        ("required fraction >=", lower, floor)
    ]:
        print(name, rounded(value * 10**9), "/ 10^9")
    assert energy > Fraction(1, 2)
    assert mass < Fraction(5867, 10000)
    assert lower > Fraction(586, 1000)


if __name__ == "__main__":
    main()
