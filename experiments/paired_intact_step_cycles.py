#!/usr/bin/env python3
"""Exact checks for paired-intact-step-cycles.md using only the standard library.

The construction of the trial table can be changed independently of the
verification. The verifier uses integer arithmetic for all row minima, and
rational bounds for elementary functions, interpolation and final constants.
"""

from fractions import Fraction as F
from math import factorial

R = 256
HISTORY = 128
ROWS = R * HISTORY
S = 1 << 24
PI = F("3.141592653589793238462643383279")
PI_HI = PI + F(1, 10**30)
POINTS = (-50, -25, -15, -10, -5, 0, 2, 4, 6, 8, 10, 12, 15, 18, 20, 25,
          30, 40, 60, 80, 100, 125, 150, 175, 200, 250)
D_VALUES = (F(1, 3), F(1))
TARGETS = (F(".003004"), F(".003624"))
GRID_LOSSES = (F(8152044458516953, 2748779069440000000),
               F(1231863065870203, 343597383680000000))
ALPHA = F(".39")
LAMBDA = F(".0988")
RHO_LO = F(".834988872")
RHO_HI = F(".834988873")
TAU_HI = F(".157576766")
BETA_LO = F(".04717930")
DEN = 10**8
CELLS = 12
MASS_SCALE = 10**6

# Weight in millionths, then the indices on the longer and shorter paths.
WALKS = (
    (6670, 13, 24, 24, 30, 31),
    (8829, 14, 19, 27, 30, 30),
    (4016, 14, 24, 26, 32, 32),
    (6096, 15, 15, 30),
    (6401, 15, 16, 27, 29, 29),
    (3493, 16, 17, 27, 30, 30),
    (247, 16, 19, 27, 31, 31),
    (11079, 16, 25, 25, 33, 33),
    (2238, 16, 26, 26, 34, 34),
    (513, 16, 27, 27, 35, 35),
    (12766, 17, 17, 34),
    (11147, 18, 18, 25, 29, 32),
    (11493, 18, 27, 28, 34, 39),
    (14608, 19, 19, 23, 29, 32),
    (4532, 20, 20, 26, 33, 33),
    (3917, 20, 20, 40),
    (13135, 20, 21, 41),
    (11986, 20, 26, 26, 36, 36),
    (546, 20, 28, 28, 38, 38),
    (3549, 21, 21, 42),
    (9166, 21, 22, 43),
    (7250, 21, 23, 44),
    (8227, 21, 27, 27, 37, 38),
    (1754, 21, 28, 28, 30, 47),
    (13743, 22, 22, 22, 31, 35),
    (114, 22, 24, 46),
    (10148, 23, 23, 23, 31, 38),
    (955, 23, 23, 28, 37, 37),
    (11551, 24, 24, 24, 35, 37),
    (5637, 24, 28, 28, 40, 40),
    (3432, 25, 25, 25, 29, 46),
    (5378, 25, 25, 26, 31, 45),
    (2904, 26, 26, 26, 39, 39),
    (3789, 28, 28, 28, 42, 42),
)


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def angle_grid():
    """Integer samples of C(w,x) on one period of the fine grid."""
    def atan(b, n):
        return sum(F((-1)**j, (2*j + 1) * b**(2*j + 1)) for j in range(n))

    # Machin's identity and alternating series bounds.
    lo = 16 * atan(5, 24) - 4 * atan(239, 25)
    hi = 16 * atan(5, 25) - 4 * atan(239, 24)
    check(PI < lo < hi < PI_HI, "pi bracket")
    check(S * (PI_HI - PI + PI_HI**46 / factorial(46)) < 1, "cosine error")

    def sample(i):
        x = PI * i / R
        return int(S * sum((-1)**(k+1) * x**(2*k) / factorial(2*k)
                           for k in range(1, 23)))

    values = [sample(i) for i in range(R + 1)]
    values += values[-2:0:-1]
    return [[v + values[r-i] - values[r] for i, v in enumerate(values)]
            for r in range(2 * R)]


def fine_row(top, bottom=None):
    """The row at top or halfway to bottom, rounded down in table units.

    The diagonal from (r,i) to (r+1,i+1) has constant x-w.
    """
    out = [0] * (2 * len(top))
    if bottom is None:
        out[::2] = top
        bottom = top
    else:
        out[::2] = [(a+b)//2 for a, b in zip(top, bottom)]
    out[1::2] = [(a+b)//2 for a, b in zip(top, bottom[1:] + bottom[:1])]
    return out


def expanded_rows(table):
    for i, row in enumerate(table):
        yield fine_row(row)
        yield fine_row(row, table[(i+1) % len(table)])


def candidate(grid):
    """Backward iteration. Store a table at half resolution between steps."""
    def cost(c):
        return int(S * min(reward(F(c, S), d) for d in D_VALUES))

    costs = [[cost(c) for c in row[::2]] for row in grid[::2]]
    table = [[0] * (R // 2)] * (ROWS // 2)
    for _ in range(26):
        new = []
        for i, row in enumerate(expanded_rows(table)):
            total = [x+y for x, y in zip(row, costs[i % R])]
            values = [min(x, y) for x, y in zip(total, total[R//2:])]
            offset = values[0]
            values = [x-offset for x in values]
            if i < ROWS // 2:
                new.append(values)
            else:
                j = i - ROWS // 2
                new[j] = [min(x, y) for x, y in zip(new[j], values)]
        table = new
    return list(expanded_rows(table))


def reward(z, d):
    """A concave lower bound after applying the sharp grid estimate."""
    def value(u):
        x = z + u * BETA_LO
        rho = RHO_LO if x >= 0 else RHO_HI
        return (1-d*(1-rho))*x - d*TAU_HI*x*x/2 - ALPHA*(z+LAMBDA*u)
    return min(value(0), value(1))


def secants():
    """Use the secant on each interval of possible conditional means."""
    check(POINTS[0] == -50 and POINTS[-1] == 250, "secant coverage")
    terms = []
    for index, d in enumerate(D_VALUES):
        for i, j in zip(POINTS, POINTS[1:]):
            l, r = F(i, 100), F(j, 100)
            check(l < r, "mesh order")
            a, b = reward(l, d), reward(r, d)
            slope = (b-a)/(r-l)
            check(0 < slope < F(2, 3), "secant slope")
            terms.append((int(slope * DEN), a-l*slope, index))
    return sorted(terms)


def lower_envelope(slopes, order, initial, terminal, start, stop):
    """Lower envelope of m*s + b for integer s in [start,stop].

    Visit lines in order of nonincreasing slope. A retained line stores
    the first integer where it beats or ties its predecessor. Pop any
    predecessor losing its entire interval. Equal slopes use the lower
    intercept. No real arithmetic is used at crossings.
    """
    lines = []
    for i in order:
        m = slopes[i]
        b = DEN * (initial[i] - terminal[i])
        while lines:
            a, c, left = lines[-1]
            if a == m:
                if c <= b:
                    break
            else:
                first = -((c-b) // (a-m))
                if first > stop:
                    break
                if first > left:
                    lines.append((m, b, first))
                    break
            lines.pop()
        else:
            lines.append((m, b, start))
    return lines


def verify_table(table, grid):
    check(len(table) == ROWS and all(len(row) == R for row in table), "table size")
    check(all(type(x) is int and abs(x) < 100*S for row in table for x in row),
          "table range")
    terms = secants()
    order = [sorted(range(2*R), key=row.__getitem__, reverse=True) for row in grid]
    sums = [0] * len(terms)
    for i, initial in enumerate(expanded_rows(table)):
        j = i % (2 * R)
        terminal = table[i % ROWS] * 2
        lines = lower_envelope(grid[j], order[j], initial, terminal,
                               terms[0][0], terms[-1][0])
        pos = 0
        for k, (slope, _, _) in enumerate(terms):
            while pos+1 < len(lines) and lines[pos+1][2] <= slope:
                pos += 1
            m, b, _ = lines[pos]
            value = m*slope + b
            sums[k] += value
            # Cross-check the envelope on representative rows, including seams.
            if i in (0, 1, 2*ROWS-1) or i % 2017 == 0:
                direct = min(c*slope + DEN*(u-v)
                             for c, u, v in zip(grid[j], initial, terminal))
                check(value == direct, "row minimum")

    # The slope is rounded down in units of 1/DEN. The intercept is exact.
    error = (3*PI_HI**2/(8*R**2) + F(6, S)) * F(2, 3) + F(5, 2*DEN)
    for index, (d, target) in enumerate(zip(D_VALUES, TARGETS)):
        loss = max(-F(total, DEN * 2 * ROWS * S) - intercept
                   for total, (_, intercept, i) in zip(sums, terms) if i == index)
        check(loss == GRID_LOSSES[index], f"grid sum at d={d}")
        check(loss + error < target, f"conditional bound at d={d}")
        print(f"d={d}  grid loss {loss}  verified below {target}", flush=True)


def verify_packing():
    """Check edge densities at grid points using lower bounds for log."""
    n = CELLS
    totals = {3: 0, 5: 0}
    mass = [0] * (4*n + 1)
    for weight, *edges in WALKS:
        k = len(edges)
        j = (k+1)//2
        check(weight > 0 and k in totals, "walk weight and size")
        check(sum(edges[:j]) == sum(edges[j:]), "closing equation")
        for i in edges:
            check(n < i < 4*n, "edge support")
            mass[i] += weight
        totals[k] += weight
    for i in range(n+1, 4*n):
        d = min(F(i, n), F(4*n, i))
        z = (d-1)/(d+1)
        lower = 2 * sum(z**j / j for j in range(1, 31, 2))
        check(F(n*mass[i], MASS_SCALE) < lower, "edge density")
    check(totals == {3: 55993, 5: 165316}, "packing totals")
    check(sum(mass) == 3*totals[3] + 5*totals[5] <= MASS_SCALE, "edge mass")
    print("Walk weights in millionths", totals, flush=True)
    return F(totals[3], MASS_SCALE), F(totals[5], MASS_SCALE)


def verify_constants(w3, w5):
    """Outward rational bounds for q, rho and the three applications."""
    n = 18
    log_lo = sum(F(2, (2*j + 1) * 3**(2*j + 1)) for j in range(n))
    log_hi = log_lo + F(9, 8) * F(2, (2*n + 1) * 3**(2*n + 1))

    def expminus(x, length):
        return sum((-x)**j / factorial(j) for j in range(length))

    check(16*log_lo > 1, "alternating exponential range")
    lo = expminus(1 / (16 * log_lo), 14)
    hi = expminus(1 / (16 * log_hi), 15)
    check(0 < lo < hi < 1, "bracket for q")
    p, P = lo*lo, hi*hi
    check(RHO_LO < F(".83498887288") < p < P < F(".83498887289") < RHO_HI,
          "bracket for rho")
    tau = 2 * hi * (1-lo)
    check(tau < TAU_HI and BETA_LO < (1-hi)/(2*hi), "reward coefficients")
    check(5*tau/2 + (1-lo)**2 < F(1, 2) < p, "monotonicity interval")
    check(LAMBDA == F(247, 2500) and ALPHA > 0, "sharp grid coefficients")

    c, e = TARGETS
    check(0 < c < e, "increasing affine cost")
    triangle = P + (1-p)**2/3 + tau*(c+e)/2
    pentagon = P + 2*(1-p)**2/5 + tau*(3*c+7*e)/10
    residual = (1+P*P)/2
    check(triangle < F(".84458731") and pentagon < F(".84642210"), "cycle bounds")
    check(triangle < pentagon < residual < F(".848603209"), "residual bound")
    check((10*pentagon + 3*residual)/13 < F(".84693"), "arbitrary prime law")
    r3, r5 = 3*(residual-triangle), 5*(residual-pentagon)
    upper = residual - w3*r3 - w5*r5 + max(r3, r5)/(16*CELLS**2)
    check(upper < F(".84614"), "uniform prime law")
    for eps, target in ((F(".0001"), F(".84459")), (F(".001"), F(".84460")),
                        (F(".016"), F(".84478"))):
        weight = (1-2*eps)/(1+eps)
        check(weight*triangle + (1-weight)*residual < target, "endpoint mixture")
    check(F(".8440650969") < p + (1-P)**2/3
          < P + (1-p)**2/3 < F(".8440650970"), "free scalar value")


def main():
    verify_constants(*verify_packing())
    grid = angle_grid()
    verify_table(candidate(grid), grid)
    print("All step bounds verified")


if __name__ == "__main__":
    main()
