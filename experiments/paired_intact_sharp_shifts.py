#!/usr/bin/env python3
"""Directed shifts and common-atom loss in paired-intact-sharp-shifts.md."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt

import numpy as np

import paired_grid_sharp as grid
from paired_grid_sharp import M, N, ROWS, Q, S, check


def near_bound(i, cosine):
    """Lower bound for psi less the interpolation margin, in table units."""
    c = int(cosine)
    chord = F(isqrt(max(0, 2 * Q * (Q - c - 2))), Q)
    upper_square = F(2 * (Q - c + 2), Q)
    psi = (118 * max(0, chord - F(".21"))**2 - 32 * upper_square) / 1032
    return int((psi - grid.margin(i)) * Q // 1)


def tangent(v, unit, cosine):
    """Two linear contributions and the subtracted cost, rounded down."""
    a, b, c, d = map(int, v)
    sine = np.roll(cosine, N // 4)

    def linear(x, y, z, w):
        re, im = 204*x + 32*z - 32*unit, 204*y + 32*w
        return (re * cosine + im * sine) // (1032 * unit)

    cost = 70*unit**2 + 102*(a*a+b*b+c*c+d*d) + 32*(a*c+b*d)
    return linear(a, b, c, d), linear(c, d, a, b), cost * Q // (1032 * unit**2)


def candidate():
    """Heuristic construction only. The proof starts at verify_table."""
    cos = grid.cosine_grid()
    sin = np.roll(cos, N // 4)
    table = grid.initial_table(cos)
    left, right, end, other = grid.indices()
    row = np.arange(ROWS)
    col = np.arange(N)
    second = (row[:, None] + col) % N
    reward = cos + cos[second] - Q - cos[(row % N)[:, None]]
    caps = np.array([near_bound(i, c) - 50 for i, c in enumerate(cos)])
    data = table.ravel()

    def difference():
        return reward + (data[left] + data[right] + 1) // 2 - data[end]

    def counts(index):
        return np.bincount(index, minlength=data.size)

    def symmetric(x):
        x = x.reshape(table.shape)
        x[:, 0] = 0
        return x + grid.reflect(x)

    def project(repeats):
        for _ in range(repeats):
            excess = difference() - caps
            excess[:, 0] = 0
            bad = excess > 0
            if not bad.any():
                return
            use = excess[bad]
            numer = np.zeros_like(data)
            weights = np.zeros_like(data)
            for field, scale in [(end, 2), (left, -1), (right, -1)]:
                index = field[bad]
                np.add.at(numer, index, scale * use)
                weights += abs(scale) * counts(index)
            denom = np.maximum(14, 5 * weights)
            table[:] += (symmetric((5*numer + denom//2) // denom) + 1) // 2

    def update(v):
        D, E = difference(), data[end] - data[other]
        for _ in range(3):
            first, last, cost = tangent(v, Q, cos)
            H = 256 * (D + first + last[second])
            t, lo, hi = 0, 0, 256
            for _ in range(8):
                points = H + t * E
                k = points.argmax(axis=1)
                if E[row, k].sum() < 0:
                    lo = t
                elif t:
                    hi = t
                else:
                    break
                t = (lo + hi) // 2
            other_col = (row + k) % N
            means = np.array([f[j].sum() for j in (k, other_col) for f in (cos, sin)])
            v = (v * ROWS + 4 * means) // (5 * ROWS)
        loss = int(points[row, k].sum()) // (256 * ROWS) - cost + 5500
        if loss <= 0:
            return
        g = symmetric(sum(weight * counts(field[row, k]) for field, weight in
                          [(left, 128), (right, 128), (end, t-256), (other, -t)]))
        denom = 5 * int((g*g).sum())
        if denom:
            factor = 7 * 512 * ROWS * loss
            check(factor * int(abs(g).max()) + denom < 2**63, "table search range")
            table[:] += (denom//2 - factor*g) // denom

    seeds = np.array([
        (20, 0, 80, 0), (20, 0, 84, 0), (51, 44, 37, 38), (0, 60, 0, 60),
        (25, 55, 20, 55), (45, 35, 45, 35), (70, 30, 20, 20), (80, 45, 0, 10),
        (10, 30, 70, 35), (50, 50, 20, 50), (65, 50, 0, 0), (50, 0, 50, 0),
        (10, 30, 70, -30), (80, 40, 0, 10), (70, 60, 0, -5), (50, 70, 0, 20),
    ], dtype=np.int64) * (Q // 100)
    project(220)
    for _ in range(70):
        for seed in seeds:
            update(seed)
        project(12)
    project(420)
    return table


def verify_table(table):
    """Verify all fine vertices and cover the far part of the ball."""
    D, E, cos = grid.grid_bounds(table)
    for i in range(1, N):
        check(int(D[:, i].max()) <= near_bound(i, cos[i]), ("near", i))
    print("Near check passed", flush=True)
    second = (np.arange(ROWS)[:, None] + np.arange(N)) % N
    cache = {}

    def passes(v, limit):
        a, b, c, d = v
        key = (a, -b, c, -d) if b < 0 or (b == 0 and d < 0) else v
        if cache.get(key, 10**9) <= limit:
            return True
        first, last, cost = tangent(key, S, cos)
        H = D + first.astype(np.int32) + last.astype(np.int32)[second]
        best, pos = 10**9, 0
        for step in (32, 16, 8, 4, 2, 1):
            trials = range(0, 129, 32) if step == 32 else (pos-step, pos+step)
            for t in trials:
                if 0 <= t <= 128:
                    top = (H + (t*E + 127)//128).max(axis=1)
                    score = (int(top.sum(dtype=np.int64)) + ROWS-1)//ROWS - cost + 12
                    if score < best:
                        best, pos = score, t
                    if best <= limit:
                        cache[key] = best
                        return True
        cache[key] = best
        return False

    def cover(lo, edge):
        pairs = [(a, a+edge) for a in lo]
        if sum(min(x*x, y*y) for x, y in pairs) > S*S:
            return 0
        outer = sum(max((x-r)**2, (y-r)**2)
                    for (x, y), r in zip(pairs, (S, 0, 0, 0)))
        if 10**6 * outer <= 147**2 * S*S:
            return 0
        limit = -733 - (99000 * edge**2 + S*S-1)//(S*S)
        if all(passes(v, limit) for v in product(*pairs)):
            return 1
        check(edge > 1, ("unverified cube", lo))
        halves = [(a, a+edge//2) for a in lo]
        return sum(cover(v, edge//2) for v in product(*halves))

    boxes = product((-S, 0), (0,), (-S, 0), (-S, 0))
    leaves = sum(cover(v, S) for v in boxes)
    print("Far check passed", leaves, "cubes and", len(cache), "corners")

PI = F("3.1415926536")
Z_MAX = F(".15905937")
K_MIN = F("1.02012485")


def verify_multiplier():
    """Degree-eight lower polynomial for K^2 - |U - z|^2."""
    check(6 * (K_MIN - Z_MAX)**2 > 4, "outer frequencies")
    c = [-F(2 * (-1)**j, factorial(2*j+2)) for j in range(9)]
    c[0] += K_MIN**2 - Z_MAX**2
    for j in range(8):
        c[j] += 2 * Z_MAX * F((2**(2*j+1)-1) * (-1)**j, factorial(2*j+1))
    for i in range(384):
        a = F(i, 64)
        shifted = [sum(c[l]*comb(l, j)*a**(l-j) for l in range(j, 9)) / 64**j
                   for j in range(9)]
        for k in range(9):
            coeff = sum(shifted[j]*F(comb(k, j), comb(8, j)) for j in range(k+1))
            check(coeff > F(".0000006"), ("Bernstein", i, k))


def verify_chord():
    # Use the upper endpoint for both occurrences of pi in the coefficient
    # sum and pay the argument error in each cosine separately.
    def cosine_upper(x):
        return sum((-1)**j * x**(2*j) / factorial(2*j)
                   for j in range(11)) + F(1, 10**10)

    angles = [PI / 2**(j+1) for j in range(1, 9)]
    check(sum(4*x*cosine_upper(x) for x in angles) + PI/128 < F("5.22622"),
          "linear chord sum")
    check(sum(1-cosine_upper(4*x) for x in angles) > F("3.39454"),
          "squared chord sum")
    check(F("5.22622") < F("1.54") * F("3.39454"), "chord cost")


def verify_numbers():
    grid.verify_constants()
    check((3 + F(300, 1032))*PI**2/8 < F("4.1"), "near interpolation")
    check(2*PI/N < F(".21") and 2*PI**2 < 20, "zero strip")
    check(F(1236, 1032)*PI**2/N**2 < F(".000722"), "far interpolation")
    check((F(".21") - PI**2/N**2)**2 > 2 * F(".147")**2, "far radius")
    check(F(102, 1032) < F(".099"), "cube correction")
    verify_chord()
    verify_multiplier()

    loglo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(18))
    loghi = loglo + F(9, 8)*F(2, 37*3**37)

    def atom(log_bound, n):
        return sum((-1/(8*log_bound))**j / factorial(j) for j in range(n))

    lo, hi = F(".83498887288"), F(".83498887289")
    check(lo < atom(loglo, 14) < atom(loghi, 15) < hi, "atom")
    qlo, qhi = 1-hi, 1-lo
    J = (1 + hi**2)/2
    c = F(".1389345")
    check(c == 2 * (1-F(".93053275")), "second branch")
    P = (hi/qlo+c/2)/F("1.032")
    zlo = F(32, 1032)*(lo/qhi+c/2)
    check(F(".032")*P < Z_MAX and 1+zlo-c > K_MIN, "spectral parameters")
    check(qlo**2*(K_MIN/2-F(".102")*P) > F(".00008333"), "D penalty")
    check(qlo**2*(1+2*zlo-c)/4 > F(".00802"), "atom variance")
    check(qlo**2*(2*zlo-c)/2 > F(".00243"), "constant frequency")

    def chord(K, z):
        return lo**2-qhi**2*(F(1, 4)+F("1.54")*(K+2*z))

    check(chord(1+Z_MAX-c, Z_MAX) > F(".63428"), "first range")
    z_at_zero = F(32, 1032)*hi/qlo
    check(chord(1+z_at_zero, z_at_zero) > F(".62872"), "full range")
    check(J-qlo**2*c/4 < F(".847657459"), "reference mixture")

    small = F(".00072")
    check(F("1.414214")**2 > 2 and F(".041693")**2 > F("2.414214")*small,
          "minor coordinate")
    penalty = F(1, 13) - F(".041693") - hi*small/(12*qlo)
    check(penalty > F(".03487") and J-qlo**2*penalty < F(".8476574"), "five edges")
    check(J-qlo**2*c/4-F(".00008333")*small < F(".8476574"), "large D")
    check(F(".8476574")-F(".63428")*F(".01998") < lo, "threshold")

    z, K = F(".1368"), F(".8721")
    u = F(1, 3)
    error = F(".00044")
    check((1+PI)/10000 + F(".00002") < error, "window error")
    radius_sq = (u+z)**2 + 4*u**2 + (4*u*(u-z))**2/(16*u*z)
    check(radius_sq < (K-error)**2, "window disk")
    A = z / F(".032")
    check(K/2 == F(".102")*A and lo/qhi+(1-z-K)/2 > A, "window coefficients")
    penalty = (1+z-K)/4 - (hi/qlo+(1-z-K)/2-A)*F(".00470")
    check(penalty > 0 and J-qlo**2*penalty < F(".846902"), "window bound")
    check(chord(K, z) > F(".64235"), "window atom")
    print("Multiplier, chord and constants passed", flush=True)


if __name__ == "__main__":
    verify_numbers()
    verify_table(candidate())
