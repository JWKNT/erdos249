"""Verify the disk and deletion constants in paired-intact-disk.md.

Run with Python 3. All bounds use fractions, including the printed decimals.
"""

from fractions import Fraction as Q
from math import factorial


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def atan_lower(x):
    # The final term has a minus sign.
    return sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(16))


PI_LO = Q("3.14159265")


def sin_lower(x):
    check(0 < x <= PI_LO/4, "sine domain")
    return sum((-1)**j * x**(2*j + 1) / factorial(2*j + 1) for j in range(6))


def ln_bounds(x):
    """Enclose ln(x) for 1 <= x <= 2 by the atanh expansion."""
    check(1 <= x <= 2, "logarithm domain")
    y = (x - 1) / (x + 1)
    lo = 2*sum(y**j / j for j in range(1, 40, 2))
    return lo, lo + 2*y**41 / (41*(1 - y*y))


LN2_LO = ln_bounds(Q(2))[0]


def log2_upper(x):
    check(x >= 1, "binary logarithm domain")
    n = 0
    while x >= 2:
        x /= 2
        n += 1
    return n + ln_bounds(x)[1] / LN2_LO


def entropy_upper(a):
    return a*log2_upper(1/a) + (1-a)*log2_upper(1/(1-a))


def upper_decimal(x):
    """Round a nonnegative rational upward to nine decimal places."""
    units = -((-x.numerator * 10**9) // x.denominator)
    whole, part = divmod(units, 10**9)
    return f"{whole}.{part:09d}"


def verify(label, arrays, parameters, arc_bounds, targets):
    r, g, alpha, r1, g1, lam, gamma = map(Q, parameters)
    h_cap, gap_sum_cap, deletion_cap, margin = map(Q, targets)
    check(0 < r < r1 and 0 < g < g1, "enlargements")
    check(1 < lam < 2 and gamma > 1 and 0 < alpha < Q(1, 2), "parameters")

    def weight(k):
        return max(Q(1), 1/lam + lam**(-k))

    k_max = len(arc_bounds) + 1
    check(weight(k_max - 1) > 1 == weight(k_max), "cutoff")
    h_bound = Q(0)
    for j, u in enumerate(arc_bounds, 1):
        arc = Q(u, 10**6)
        s = sin_lower(PI_LO / 2**(j + 1)) - r1
        check(s > g1 and s*sin_lower(PI_LO*arc) > g1, f"{label} arc {j}")
        h_bound += (weight(j) - weight(j + 1))*arc
    check(h_bound < h_cap, "weighted arc sum")
    gap_sum = h_cap/(gamma - 1) + (weight(1) - 1)/(2*gamma - 1)
    check(gap_sum < gap_sum_cap < 1, "gap sum")

    deletion = entropy_upper(alpha) + alpha
    rate = log2_upper(lam*gamma)
    check(deletion < deletion_cap < margin, "deletion charge")
    check(rate + margin < Q(1, arrays), "rate margin")
    print(f"{label}  K={k_max}  H<={upper_decimal(h_bound)}  "
          f"gap sum<={upper_decimal(gap_sum)}  "
          f"rate with deletions<={upper_decimal(rate + deletion)}")


def main():
    check(PI_LO < 4*(atan_lower(Q(1, 2)) + atan_lower(Q(1, 3))), "pi")
    check(entropy_upper(Q(".0416")) < Q(".24959"), "4.16% comparison")
    verify("I", 4,
           (".00014", ".00014", ".00001", ".000141", ".000141", "1.173", "1.01365"),
           [64, 118, 231, 459, 918, 1840, 3700, 7488, 15340, 32276, 72318],
           (".004070", ".985", ".000191", ".000237"))
    verify("II", 4,
           (".0015", ".000001", ".00004", ".00151", ".0000011", "1.185", "1.003"),
           [1, 1, 2, 4, 8, 16, 33, 76, 226, 14610],
           (".000420", ".825", ".000683", ".000791"))
    verify("III", 2,
           (".04", ".04", ".000005", ".04001", ".04001", "1.33", "1.0632"),
           [19103, 37251, 83062, 242277],
           (".034865", ".999", ".000101", ".000160"))


if __name__ == "__main__":
    main()
