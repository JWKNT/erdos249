"""Integer certificate for the one-row capacity bounds modulo 210.

Run with Python 3.9+.  This has no input files or dependencies.
"""
from fractions import Fraction
from math import prod

P = (2, 3, 5, 7)
m = prod(P)
D = [prod(p - (r % p == 0) for p in P) for r in range(m)]
den = 2**m - 1
G = [sum(D[(r+j) % m] << (m-j) for j in range(1, m+1))
     for r in range(m)]
scale = 2**24


def bound(k):
    pairs = [(D[i], G[(i+k) % m]) for i in range(m)]
    # Search only for test signs. The final check uses an affine lower
    # bound valid throughout [0,9], regardless of the choice of signs.
    lo, hi = 0, 9*scale
    while hi-lo > 1:
        mid = (lo+hi)//2
        base, slope = 0, 0
        for d, g in pairs:
            a = mid*d*den - g*scale
            x = (2*scale if a <= 0
                 else max(scale, min(2*scale, g*scale**2//a)))
            # At x/scale switch the sign from +1 to -1 in the integral.
            base += g*(4*x*scale + 2*x*x - 11*scale**2)
            slope += d*(5*scale**2 - 2*x*x)
        if slope > 0:
            hi = mid
        else:
            lo = mid
    # Use pi < 22/7 and 2*scale**2 as common denominator for integrals.
    return Fraction(6*49*(base + min(0, 9*den*slope)),
                    22**2 * sum(D) * 2*scale**2 * den)


if __name__ == "__main__":
    for parity, threshold in [(0, Fraction(600, 1000)), (1, Fraction(336, 1000))]:
        lower, k = min((bound(k), k) for k in range(parity, m, 2))
        print("parity", parity, "minimum at", k, "lower bound",
              lower.numerator*10**6 // lower.denominator, "millionths")
        if lower <= threshold:
            raise ArithmeticError("insufficient lower bound")
