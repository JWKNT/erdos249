"""A rational upper bound on a two-time extremum. Run with Python 3."""

from fractions import Fraction
from math import factorial

A, N, UNIT = 32, 128, 10**9
assert N % A == 0


def upper_cos(index):
    """Round 10^9 cos(2 pi index/N) upwards by Taylor's formula."""
    x = Fraction(628318, 100000) * min(index, N - index) / N
    # 6.28318 < 2*pi. On [0,pi] cosine decreases, and the tail
    # after the term of degree 20 starts negative and alternates.
    c = sum((-1)**k * x**(2*k) / factorial(2*k) for k in range(11))
    return -((-c.numerator * UNIT) // c.denominator)


def main():
    co = [upper_cos(i) for i in range(N)]
    values = [[2*co[i] + co[(2*i + a*(N//A)) % N]
               for i in range(N)] for a in range(A)]
    best = max(sum(max(f[i] + g[(i+z) % N] for i in range(N))
                   for z in range(N)) for f in values for g in values)
    grid = Fraction(best, 6*N*UNIT)
    rounding = Fraction(10, 6) * (Fraction(1, A*A) + Fraction(6, N*N))
    print("grid", grid, "rounding", rounding, "upper", grid + rounding)
    assert grid + rounding < Fraction(58, 100)


if __name__ == "__main__":
    main()
