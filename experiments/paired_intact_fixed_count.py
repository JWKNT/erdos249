"""Exact checks of finite identities in paired-intact-fixed-count.md.

This does not test asymptotic estimates or the value of the infinite series.
"""

from fractions import Fraction
from math import gcd, lcm


def test_affine_part():
    """Build the retained proper-divisor sum independently by enumeration."""
    limit = 1300
    phi = [0] + [sum(gcd(a, n) == 1 for a in range(1, n + 1))
                 for n in range(1, limit + 1)]
    checks = 0
    for primorial in (2, 6, 30, 210):
        h = 2 * primorial
        proper = [0] * (limit + 1)
        for d in range(2, limit // 2 + 1):
            for q in range(2, limit // d + 1):
                if gcd(q, primorial) == 1:
                    proper[q * d] += phi[d]
        remainder = [v + p for v, p in zip(proper, phi)]
        for u in range(1, limit // (2 * h) + 1):
            stride = u * h
            for n in range(2, limit - 2 * stride + 1):
                assert remainder[n] + remainder[n + 2 * stride] == 2 * remainder[n + stride]
                checks += 1
    return checks


def test_changes_of_stride():
    """Check the model factor, the six shifts and the order descent."""
    checks = 0
    for h in (4, 12, 60, 420):
        x = 1 << h
        modulus = (x - 1) * (x * x - 1)
        for k in (1, 5, 127, modulus - 1):
            for u in range(1, 45):
                p = (x**u - 1) ** 2
                assert (k * p - (u % 2) * k * (x - 1)**2) % modulus == 0
                left = (x**(u + 1) - 1)**2 + x * (x**(u - 1) - 1)**2
                right = (1 + x) * p + (x**(2*u - 1) + x**(2*u)) * (x - 1)**2
                assert left == right
                before = Fraction(k * (x - 1)**2, modulus) % 1
                after = Fraction(k * p, modulus) % 1
                assert after == (sum(x**j for j in range(u))**2 * before) % 1
                assert before.denominator % after.denominator == 0
                checks += 1
    return checks


def test_nested_lags():
    """Use modular arithmetic for the possibly very long geometric sums."""
    checks = 0
    for first in (1, 2, 9, 12, 45):
        for order in range(1, 60, 2):
            modulus = order * ((1 << first) - 1)
            # A period of 2**first modulo order divides lcm(1,...,order).
            # Repeating that many powers a multiple of order times suffices.
            lag = first * lcm(*range(1, order + 1)) * order
            assert (pow(2, lag, modulus) - 1) % modulus == 0
            checks += 1
    return checks


def centered(turn):
    return (turn + Fraction(1, 2)) % 1 - Fraction(1, 2)


def test_cyclic_correction():
    """Correct a perturbed periodic doubling orbit by a cyclic sum."""
    checks = 0
    for length in range(1, 51):
        period = (1 << length) - 1
        for k in (0, 1, 17, 104729):
            target = [Fraction(k << j, period) % 1 for j in range(length)]
            theta = [(t + Fraction(j**2 % 17 - 8, 1000)) % 1
                     for j, t in enumerate(target)]
            errors = [centered(theta[(j + 1) % length] - 2 * theta[j])
                      for j in range(length)]
            for j, angle in enumerate(theta):
                correction = sum((1 << (length - v - 1)) * errors[(j + v) % length]
                                 for v in range(length)) / period
                assert (angle + correction) % 1 == target[j]
                checks += 1
    return checks


if __name__ == "__main__":
    print("Affine second differences", test_affine_part())
    print("Model and stride changes", test_changes_of_stride())
    print("Nested lags", test_nested_lags())
    print("Cyclic corrections", test_cyclic_correction())
