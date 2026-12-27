#!/usr/bin/env python3
"""Integer certificates for paired-intact-fresh.md. Standard library only."""

from fractions import Fraction as F
from math import factorial, floor, lcm

from paired_intact_step_cycles import (
    DEN, HISTORY, PI_HI, POINTS, R, ROWS, S,
    angle_grid, check, expanded_rows, lower_envelope,
)

# (exponent, maximum spatial slack) -> (quadratic coefficient, beta, lambda, cap)
ANGULAR = {
    (2, 468): (F(".0645"), F(".440"), F(".047179"), F(".002292")),
    (4, 468): (F(".0631"), F(".660"), F(".071325"), F(".001491")),
    (2, 698): (F(".0759"), F(".420"), F(".047179"), F(".002398")),
    (4, 698): (F(".0743"), F(".640"), F(".071325"), F(".001602")),
}


def trial_table(grid, t, beta):
    """Construct a potential by backward iteration on a coarser grid."""
    def cost(c):
        return c - floor(beta*c) - floor(t*c*c/S)

    costs = [[cost(c) for c in row[::2]] for row in grid[::2]]
    table = [[0] * (R // 2)] * (ROWS // 2)
    for _ in range(26):
        new = []
        for i, row in enumerate(expanded_rows(table)):
            total = [x+y for x, y in zip(row, costs[i % R])]
            folded = [min(x, y) for x, y in zip(total, total[R//2:])]
            values = [x-folded[0] for x in folded]
            if i < ROWS // 2:
                new.append(values)
            else:
                j = i - ROWS // 2
                new[j] = [min(x, y) for x, y in zip(new[j], values)]
        table = new
    return list(expanded_rows(table))


def secants(t, beta, lam):
    """Exact slopes and constants after paying for the Bessel deficit."""
    check(POINTS[0] == -50 and POINTS[-1] == 250, "range of secants")
    terms = []
    for i, j in zip(POINTS, POINTS[1:]):
        left, right = F(i, 100), F(j, 100)
        m = 1 - t*(left+right)
        slope = (m-beta)*DEN
        check(left < right and 0 < slope < DEN and slope.denominator == 1,
              "exact integer slope")
        intercept = t*left*right - max(0, F(".0988")*beta-m*lam)
        terms.append((int(slope), intercept))
    return sorted(terms)


def certify_table(grid, key):
    t, beta, lam, cap = ANGULAR[key]
    table = trial_table(grid, t, beta)
    check(len(table) == ROWS == R*HISTORY and all(len(row) == R for row in table),
          "potential dimensions")
    check(all(type(v) is int and abs(v) < 100*S for row in table for v in row),
          "potential bound")
    terms = secants(t, beta, lam)
    order = [sorted(range(2*R), key=row.__getitem__, reverse=True) for row in grid]
    sums = [0] * len(terms)
    for i, initial in enumerate(expanded_rows(table)):
        j = i % (2*R)
        terminal = table[i % ROWS] * 2
        lines = lower_envelope(grid[j], order[j], initial, terminal,
                               terms[0][0], terms[-1][0])
        pos = 0
        for k, (slope, _) in enumerate(terms):
            while pos+1 < len(lines) and lines[pos+1][2] <= slope:
                pos += 1
            a, b, _ = lines[pos]
            value = a*slope+b
            sums[k] += value
            if i in (0, 1, 2*ROWS-1) or i % 2017 == 0:
                direct = min(c*slope + DEN*(u-v)
                             for c, u, v in zip(grid[j], initial, terminal))
                check(value == direct, "envelope check")

    loss = max(-F(total, DEN*2*ROWS*S) - intercept
               for total, (_, intercept) in zip(sums, terms))
    error = 3*PI_HI**2/(8*R**2) + F(6, S)
    print(f"{key}  grid loss {loss}  cap {cap}", flush=True)
    check(loss + error < cap, f"angular estimate {key}")


# kernel, lower-side weight, alias gain, spatial slack (all in thousandths),
# four- and eight-site thresholds (in hundred-thousandths).
CASES = (
    ("E", 374, 684, 343, 84330, 84318),
    ("E", 416, 413, 384, 84344, 84332),
    ("E", 500,   0, 468, 84372, 84360),
    ("E", 564,-230, 534, 84396, 84384),
    ("W", 404, 684, 573, 84410, 84397),
    ("W", 438, 413, 621, 84426, 84414),
    ("K", 416, 684, 698, 84452, 84440),
)

P_LO = F(".83498887288")
P_HI = F(".83498887289")
U_LO = {2: F(".91377725561"), 4: F(".95591697108")}
C_HI = {2: F(".157576766"), 4: F(".154025255")}


def verify_parameters():
    """Elementary series brackets and the two selector bounds."""
    n = 18
    log_lo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(n))
    log_hi = log_lo + F(9, 8)*F(2, (2*n+1)*3**(2*n+1))

    def expminus(x, count):
        return sum((-x)**j/factorial(j) for j in range(count))

    check(8*log_lo > 1, "exponential range")
    check(P_LO < expminus(1/(8*log_lo), 14)
          < expminus(1/(8*log_hi), 15) < P_HI, "rho")
    check(3*P_LO**2-2 > F(".0916"), "quiet coefficient")
    for a in (2, 4):
        u = U_LO[a]
        v = u+F(2, 10**11)
        check(u**a < P_LO and v**a > P_HI, "root")
        check((2*u-1)**a > F(".684"), "minimum field")
        check(a*v**(a-1)*(1-u) < C_HI[a], "linear coefficient")
        c_lo = a*u**(a-1)*(1-v)
        check((1-P_LO-c_lo)/c_lo < F(".072"), "maximum lambda")
    # The raw cutoff is tested at all eight sites in both cases.
    r = U_LO[4]+F(2, 10**11)
    quiet = F(".1832")*((r+F(2, 10**7)*(1-r))**8-P_LO**2)/P_LO**2
    check(quiet < F(5, 10**8), "quiet error")
    b = F(".684")
    check(F(".708")**2 > F(1, 2), "square root")
    check(F(".637")*F("3.14159") > 2, "absolute cosine")
    check(b-F(8, 3)/F("3.14159")**2 > F(".413"), "integrated alias")
    for q, x, cap in ((F(".708"), F(".339"), F(".268")),
                      (F(".637"), F(".3214"), F(".230"))):
        value = 2*(q*x*(1-x*x)-b*x*x)
        slope = 2*(q*(1-3*x*x)-2*b*x)
        check(value+max(-slope*x, slope*(1-x)) < cap, "cubic tangent")
    check(F(".708")-b < F(".268"), "exceptional angles")


def kernel_samples(family, n):
    """Real and imaginary integer numerators at j/n, 0 <= j <= 4n."""
    coefficients = []
    for j in range(61):
        moment = F(2**(j+1)-1, j+1)
        other = {"E": F(2+2**j, 3), "W": moment, "K": F(1)}[family]
        coefficients.append(moment*other*(-1)**(j//2)/(n**j*factorial(j)))
    scale = lcm(*(q.denominator for q in coefficients))
    h = [int(q*scale) for q in coefficients]

    def poly(row, i):
        v = 0
        for c in row[::-1]:
            v = v*i*i+c
        return v

    return scale, [(poly(h[::2], i), i*poly(h[1::2], i))
                   for i in range(4*n+1)]


def verify_multipliers():
    n = 4000
    check(F(16**61, factorial(61)) < F(1, 10**9), "Taylor remainder")
    check((2+1/F("1.99999"))/6 < F(".417"), "endpoint tails")
    for family in "EWK":
        scale, samples = kernel_samples(family, n)
        tail = F(".417") if family == "E" else F(1, 2)
        for f, a, g, d, _, _ in CASES:
            if f != family:
                continue
            check(268 < d <= 698 and g <= 1368, "slack")
            for x, y, z in ((1000, 2*a, 0), (1000, 2000-2*a, a*g),
                            (1000-2*a, 2000-2*a, 0)):
                top = max((x*scale-y*re)**2+(y*im)**2 for re, im in samples)
                cap = 1000+d+F(z, 1000)
                error = y*(F(3, 2*n)+F(1, 10**9)+F(6, 100000))
                check(cap > 1000 and top < (scale*(cap-error))**2,
                      f"kernel {(f, a, x, y)}")
                check(abs(x)+y*tail < cap, "large argument")


def verify_scores():
    for kernel, alpha, _, d0, target4, target8 in CASES:
        d = F(d0, 1000)
        s = 1-P_LO
        for a, target in ((2, target4), (4, target8)):
            c = C_HI[a]
            t, beta, lam, cap = ANGULAR[a, 468 if d0 <= 468 else 698]
            check(0 < lam < (1-P_HI-c)/c and beta > 0, "deficit")
            check(c*(1+d)/(2*(1+P_LO)-d*s) < t, "quadratic coefficient")
            check((2*(1+P_LO)-d*s)/4 > (1+d)*F(".5")/2,
                  "monotonicity")
            linear = c*(2*(1+P_HI)-d*(1-P_HI))/4
            upper = (1+P_HI)**2/4+d*s**2/8+linear*cap+F(3, 10**7)
            check(upper < F(target, 100000), f"score {(kernel, alpha, a)}")
        print(f"{kernel}  lower weight {alpha}/1000  "
              f"below {target4}/100000 and {target8}/100000", flush=True)


def main():
    grid = angle_grid()
    verify_parameters()
    verify_multipliers()
    verify_scores()
    for key in ANGULAR:
        certify_table(grid, key)
    print("All fresh-scan checks passed")


if __name__ == "__main__":
    main()
