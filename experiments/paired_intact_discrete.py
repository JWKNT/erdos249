"""Outward rational bounds for the constants in paired-intact-discrete.md."""

from fractions import Fraction as F
from math import factorial


def taylor(x, odd, terms):
    # For sine, cosine and arctangent below, an even number of terms
    # is a lower bound and an odd number an upper bound.
    return sum((-1)**j * x**(2*j + odd) / factorial(2*j + odd)
               for j in range(terms))


def arctangent(x, terms):
    return sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(terms))


def main():
    # Machin's formula and the positive series for 2 atanh(1/3).
    pi_lo, pi_hi = F("3.1415926"), F("3.1415927")
    assert pi_lo < 16*arctangent(F(1, 5), 8) - 4*arctangent(F(1, 239), 3)
    assert pi_hi > 16*arctangent(F(1, 5), 9) - 4*arctangent(F(1, 239), 4)
    log_lo = 2*sum(F(1, 3**(2*j + 1)*(2*j + 1)) for j in range(10))
    root_lo = F("1.73205")
    assert root_lo**2 < 3
    lam = (F(2, 3) + 4/pi_lo*(1 - root_lo/2)) / (8*log_lo)
    assert lam < F(".151")
    # exp(x) <= 1/(1-x) for 0 <= x < 1.
    upper = F(".151") / (1 - F(16, 10000))
    assert upper / (1 - upper) < F(".1783")
    assert F("1.101") / (2*pi_hi) > F(".1752")
    assert F(64, 2**30) < F("6e-8")
    assert (8*pi_hi + 8 + 4*pi_hi)*F("6e-8") < F("1e-5")

    q, alpha = F(".9999"), F(".179")
    r = 1 / (2*q)
    linear = 2*alpha*(sum(r**j * taylor(pi_lo / 2**(j+2), 0, 7)
                         for j in range(3)) + r**3 / (1 - r))
    cubic = alpha/2 * taylor(pi_hi/4, 0, 6) * (F(1, 6) - (pi_hi/4)**2 / 120)
    assert linear < F(".5959") and cubic > F(".01")

    def lower_a(lo, hi):
        # All actual arguments are in [0, pi/2], including the right
        # endpoint for which hi can slightly exceed pi/2.
        assert 0 <= lo <= hi <= pi_hi/2
        return max(0, taylor(lo, 1, 8) - F(".101")) - F(".596")*hi + lo**3/100

    corner = (F(".10117"), F(".10118"))
    assert taylor(corner[0], 1, 7) < F(".101") < taylor(corner[1], 1, 8)
    first = lower_a(pi_lo/6, pi_hi/6)
    last = lower_a(pi_lo/2, pi_hi/2)
    assert first > 0 and last > 0
    inside = lower_a(*corner) + q*lower_a(pi_lo/2 - 2*corner[1],
                                         pi_hi/2 - 2*corner[0])
    assert q*last > F(".0015")
    assert inside > F(".028")
    assert (1+q)*first > F(".176")
    assert 4*q/2 > (F(".06")/3 + F(".24")*q)*pi_hi/2
    print("Exact bounds verified for the finite tests and the 1.101/N margin.")


if __name__ == "__main__":
    main()
