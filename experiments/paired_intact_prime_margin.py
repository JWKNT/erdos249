"""Exact rational checks for the moving-prime arcs and the 1.101/N margin."""

from fractions import Fraction as F
from math import factorial


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def atan_bounds(x):
    # Alternating series, stopping first at a negative term.
    lo = sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(20))
    return lo, lo + x**41 / 41


def pi_bounds():
    # tan(atan(1/2) + atan(1/3)) = 1, with both angles below pi/4.
    a, b = atan_bounds(F(1, 2))
    c, d = atan_bounds(F(1, 3))
    return 4*(a+c), 4*(b+d)


def mu_bounds():
    # ln 2 = 2 atanh(1/3). Bound the omitted terms by a geometric sum.
    x = F(1, 3)
    lo = 2*sum(x**j / j for j in range(1, 32, 2))
    hi = lo + 2*x**33 / (33*(1-x*x))
    return 1/(16*hi), 1/(16*lo)


def cos_bounds(x):
    check(0 <= x < F(3, 2), "cosine series domain")
    # The remainder starting at degree 20 alternates with decreasing terms.
    lo = sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(10))
    return lo, lo + x**20 / factorial(20)


def arc_bounds(cosine_squared, lower, upper):
    """Verify endpoints for acos(sqrt(cosine_squared))/pi."""
    lo, hi = F(lower), F(upper)
    pi_lo, pi_hi = pi_bounds()
    check(0 < lo < hi < F(1, 2), "arc domain")
    left = cos_bounds(pi_hi*lo)[0]
    right = cos_bounds(pi_lo*hi)[1]
    check(0 < right and 0 < left, "positive cosines")
    check(right**2 < cosine_squared < left**2, "arc endpoints")
    return lo, hi


def probability_bounds(a):
    """Lower bounds for one neighbor and for the union over both signs."""
    lo, hi = mu_bounds()
    check(0 < a <= 1 and 0 < lo < hi < F(1, 6), "probability domain")
    # f(a) = mu*a - 3*mu^2*(2*a-a^2)
    #      = mu*a*(1-6*mu) + 3*(mu*a)^2, increasing in a.
    linear = lo*a*(1-6*hi)
    single = linear + 3*(lo*a)**2
    # The opposite-sign pair cost 6*(mu*a)^2 cancels the quadratic terms.
    return single, 2*linear


def main():
    b = F("1.102")
    check(b > F("1.101"), "positive slack at the receiver")
    a0, a0_hi = arc_bounds(b*b/4, ".3142464", ".3142465")
    a1, a1_hi = arc_bounds(b*b/2, ".2156095", ".2156096")

    # In turns the two arcs have centers 0 and 1/8 and radii a0/4 and a1/2.
    # Their overlap is the interval (1/8 - a1/2, a0/4).
    check(a1_hi/2 < F(1, 8) and a0_hi/4 < F(1, 8), "joint arc geometry")
    joint = a0/4 + a1/2 - F(1, 8)
    check(joint > F(".06136"), "joint arc length")
    single, both = probability_bounds(joint)
    check(single > F(".00263") > F(".0025"), "one neighbor, both cutoffs")
    check(both > F(".00507") > F(".005"), "both neighbors, both cutoffs")

    # The rotated arc of length a1 can meet at most one of the two
    # antipodal components, each of length a0/2.
    check(a0_hi/2 < a1 and a1_hi < (1-a0_hi)/2, "fixed cutoff geometry")
    fixed = a0/2 + a1
    check(fixed > F(".3727"), "fixed cutoff union length")
    check(probability_bounds(fixed)[1] > F(".0308") > F(".03"),
          "both neighbors, fixed cutoff")

    arc, _ = arc_bounds(F(".16")**2, ".4488505", ".4488506")
    check(probability_bounds(arc)[0] > F(".023"), "arbitrary rotation")

    # exp(x) <= 1/(1-x) for 0 <= x < 1.
    upper = F(".151") / (1-F(".002"))
    check(0 < upper < 1 and upper/(1-upper) < F(".17828") < F(".179"),
          "weighted comparison")
    print("Verified the arc and weight constants for 0.5% across both cutoffs "
          "and 3% at a fixed cutoff.")


if __name__ == "__main__":
    main()
