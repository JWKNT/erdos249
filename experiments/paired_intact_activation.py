"""Rational bounds for the circle integrals in paired-intact-activation.md."""

from fractions import Fraction
from math import comb

P = Fraction(17, 100)
A = (1 - P)**4
B = 4*P*(1 - P)**3
C = 1 - A - B
R = (B/A)**2
BOUNDS = {1: 695, 2: 548, 3: 464, 8: 297, 76: 99}


def moment_bounds(j, terms=100):
    """The circular mean of |A + B exp(2 pi i x)|**j."""
    if 2*terms <= j or R >= 1:
        raise ValueError("Insufficient terms or radius too large")
    term = A**j
    lower = term
    for i in range(1, terms + 1):
        term *= R*Fraction(j - 2*i + 2, 2*i)**2
        lower += term
    return lower, lower + term*R/(1 - R)


def verify():
    moments = [moment_bounds(j) for j in range(max(BOUNDS) + 1)]
    for k, bound in BOUNDS.items():
        lower, upper = (
            sum(comb(k, j)*C**(k - j)*moments[j][s] for j in range(k + 1))
            for s in (0, 1)
        )
        if not lower <= upper < Fraction(bound, 1000):
            raise ArithmeticError(f"Failed for k={k}")
        print(k, lower*10**9 // 1, upper*10**9 // 1 + 1)


if __name__ == "__main__":
    verify()
