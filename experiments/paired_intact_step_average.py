#!/usr/bin/env python3
"""Rational checks for paired-intact-step-average.md.

Run with Python 3.9 or later and NumPy. The potential is generated first.
Its verification uses the integer entries, independently of how they were found.
"""

from fractions import Fraction as F
from math import factorial, lcm

import numpy as np

R = 256
LIFT = 64
ROWS = LIFT * R
SCALE = 1 << 26
PI = F("3.141592653589793238462643383279")
EPSILON = F(1, 10_000)
ANGLE_BOUND = F(".00470")

# Step law, coefficient of v^2, coefficient of z^2, final upper bound.
CASES = (
    ("arbitrary", F(3), F(".84"), F(".84815")),
    ("uniform", F(3), F(".71"), F(".84727")),
    ("endpoints", F(7, 2), F(".455"), F(".84555")),
)


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def verify_pi():
    """Use Machin's identity and alternating Taylor bounds."""
    def atan(b, n):
        return sum(F((-1) ** j, (2 * j + 1) * b ** (2 * j + 1)) for j in range(n))

    lo = 16 * atan(5, 24) - 4 * atan(239, 25)
    hi = 16 * atan(5, 25) - 4 * atan(239, 24)
    check(PI < lo < hi < PI + F(1, 10**30), "pi bracket")
    error = F(1, 10**30) + (PI + F(1, 10**30)) ** 46 / factorial(46)
    check(error * SCALE < 1, "cosine approximation")


def cosine_cost():
    """Integer samples of 1 - cos(2 pi x), at x = j/(2R)."""
    def entry(j):
        x = PI * j / R
        return int(SCALE * sum(
            (-1) ** (k + 1) * x ** (2 * k) / factorial(2 * k)
            for k in range(1, 23)
        ))

    values = [entry(j) for j in range(R + 1)]
    return np.array(values + values[-2:0:-1], dtype=np.int64)


def reward():
    """Samples of C - .18 C^2, scaled and rounded."""
    values = cosine_cost()
    check(np.all((0 <= values) & (values <= 2 * SCALE + 2)), "cosine range")
    z = np.arange(2 * R)
    base = values[None, :] + values[(z[:, None] - z[None, :]) % (2 * R)]
    base -= values[:, None]
    check(9 * (4 * SCALE + 6) ** 2 < 2**63, "quadratic overflow")
    return base - 9 * base * base // (50 * SCALE)


def double_grid(table):
    """Periodic midpoint interpolation with downward integer roundings."""
    n, k = table.shape
    result = np.empty((2 * n, 2 * k), dtype=np.int64)
    result[::2, ::2] = table
    result[1::2, ::2] = (table + np.roll(table, -1, axis=0)) // 2
    result[:, 1::2] = (result[:, ::2] + np.roll(result[:, ::2], -1, axis=1)) // 2
    return result


def candidate(cost):
    """Thirty backward iterations with a normalization on each row."""
    table = np.zeros((ROWS, R), dtype=np.int64)
    rows = np.arange(ROWS)
    for _ in range(30):
        total = (table.reshape(-1, R, R) + cost[::2, ::2]).reshape(ROWS, R)
        last = np.minimum(total[:, :R // 2], total[:, R // 2:])
        offsets = np.minimum(last[:, 0], last[rows, rows % (R // 2)])
        last -= offsets[:, None]
        table = double_grid(np.minimum(last[:ROWS // 2], last[ROWS // 2:]))
        check(abs(table).max() < 100 * SCALE, "iteration range")
    return table


def verify_angle(table, cost):
    check(table.shape == (ROWS, R) and table.dtype == np.int64, "table format")
    check(abs(table).max() < 100 * SCALE, "potential range")
    # The 2R rows of the cost repeat LIFT times. Include a final coarse
    # row in each piece so the last midpoint uses the correct neighbor.
    total = 0
    for first in range(0, ROWS, R):
        rows = np.arange(first, first + R + 1) % ROWS
        initial = double_grid(table[rows])[:-2]
        images = np.arange(2 * first, 2 * first + 2 * R) % ROWS
        terminal = np.tile(table[images], (1, 2))
        total += int((initial - terminal + cost).min(axis=1).sum(dtype=np.int64))

    pi_hi = PI + F(1, 10**30)
    bound = -F(total, 2 * ROWS * SCALE) + F(32, SCALE) + F(8, 5) * pi_hi**2 / R**2
    check(bound < ANGLE_BOUND, "two-angle estimate")
    print("Sum of row minima", total)


def verify_multiplier(mode, a, beta):
    """Check the determinant at the Taylor grid by clearing denominators."""
    grid, degree = 2000, 60
    terms = []
    for j in range(degree + 1):
        moment = F(2 ** (j + 1) - 1, j + 1)
        if mode == "uniform":
            moment *= moment
        elif mode == "endpoints":
            moment *= F(2 + 2**j, 3)
        terms.append(moment * (-1) ** (j // 2) / (grid**j * factorial(j)))
    den = lcm(*(q.denominator for q in terms))
    real = [int(q * den) for q in terms[::2]]
    imag = [int(q * den) for q in terms[1::2]]

    def evaluate(poly, n):
        result = 0
        for coeff in reversed(poly):
            result = result * n * n + coeff
        return result

    def determinant(n):
        x = evaluate(real, n)
        y = n * evaluate(imag, n)
        return a * beta * den**2 + (a - beta) * x * den - x*x - y*y

    minimum = min(determinant(n) for n in range(4 * grid + 1))
    check(minimum > F(".008") * den**2, "grid determinant")
    check(F(16**61, factorial(61)) < F(1, 10**9), "Taylor remainder")
    check((a - beta + 2) * 3 <= 17, "derivative bound")
    error = F(17, 2 * grid) + F(6, 10**9)
    if mode == "endpoints":
        error += 6 * EPSILON * (a - beta + 2)
        tail = (F(2, 3) + F(1, 3) / (2 - EPSILON)) / 2
    else:
        tail = F(1, 2)
    check(error < F(".008") and tail < beta, "multiplier extension")


def verify_constants(a, beta, target):
    """Enclose q = exp(-1/(16 log 2)) and propagate outward bounds."""
    n = 18
    log_lo = sum(F(2, (2*j + 1) * 3**(2*j + 1)) for j in range(n))
    log_hi = log_lo + F(9, 8) * F(2, (2*n + 1) * 3**(2*n + 1))

    def expminus(x, length):
        return sum((-x) ** j / factorial(j) for j in range(length))

    q_lo = expminus(1 / (16 * log_lo), 14)
    q_hi = expminus(1 / (16 * log_hi), 15)
    check(0 < q_lo < q_hi < 1, "ratio bracket")
    p_lo, p_hi = q_lo**2, q_hi**2
    check(F(".83498887288") < p_lo < p_hi < F(".83498887289"), "bias bracket")
    c_lo = ((1 + p_lo) - beta * (1 - p_lo)) / 2
    c_hi = ((1 + p_hi) - beta * (1 - p_hi)) / 2
    d = (a + beta) / 4
    t_hi = 2 * q_hi * (1 - q_lo)
    check(d * (5 * t_hi + (1 - q_lo)**2) < c_lo, "Bessel remainder")
    check(d * t_hi < F(".18") * c_lo, "quadratic coefficient")
    bound = p_hi + (1 + beta) * (1 - p_lo)**2 / 4 + c_hi * t_hi * ANGLE_BOUND
    check(bound < target, "final bound")


def main():
    verify_pi()
    cost = reward()
    verify_angle(candidate(cost), cost)
    for mode, a, beta, target in CASES:
        verify_multiplier(mode, a, beta)
        verify_constants(a, beta, target)
        print(mode, "verified below", target)


if __name__ == "__main__":
    main()
