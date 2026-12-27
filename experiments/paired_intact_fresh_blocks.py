#!/usr/bin/env python3
"""Certificates for paired-intact-fresh-blocks.md, using Python 3 and NumPy.

The witnesses are computed before checking them. Verification uses integer
arrays and rational bounds. Run from the repository root with
python3 -B experiments/paired_intact_fresh_blocks.py
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, isqrt, lcm

import numpy as np

from paired_grid_sharp import (
    M,
    N,
    ROWS,
    S,
    Q,
    check,
    cosine_grid,
    grid_bounds,
    indices,
    margin,
    reflect,
    verify_constants,
)

PI = F("3.1415926536")
PI_LO = PI - F(1, 10**10)
RHO_LO = F(".83498887288")
RHO_HI = F(".83498887289")
U_LO = F(".95591697108")
U_HI = F(".95591697110")
T_LO = F(".1540252541")
T_HI = F(".1540252544")


def check_constants():
    """Enclose rho by series and verify the angular and variance margins."""
    verify_constants()
    log2 = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(18))
    log2_hi = log2 + F(9, 8) * F(2, 37 * 3**37)

    def decay(x, n):
        return sum((-x) ** j / factorial(j) for j in range(n))

    check(
        RHO_LO < decay(1 / (8 * log2), 14) < decay(1 / (8 * log2_hi), 15) < RHO_HI,
        "rho",
    )
    check(U_LO**4 < RHO_LO and U_HI**4 > RHO_HI, "fourth root")
    check(T_LO < 4 * U_HI**3 * (1 - U_HI) < 4 * U_LO**3 * (1 - U_LO) < T_HI, "slope")
    check((2 * U_LO - 1) ** 4 > F(".69129"), "field minimum")
    r = (1 - U_LO) / U_LO
    check(r / 2 + r**2 + r**3 / 4 < F(4, 11) * F(".07132"), "imaginary part")
    check(F(3, 2) * ((1 - U_HI) / U_HI) - r**2 > F(".064"), "negative parts")
    check(
        2 * T_HI**3 / (27 * F(".834") ** 2 * F(".845")) < F(".000461"),
        "variance correction",
    )
    check((1 - F(".064")) ** 3 < F(".821"), "cubic")
    check(
        F(".000461") * F(".821") < min(F(".00044"), F(".00028") * F("1.2") ** 2),
        "cubic absorption",
    )

    a, b = F(".07132"), F(".07133")
    ell = F(".04197")
    check(a < (1 - RHO_HI) / T_HI - 1 and (1 - RHO_LO) / T_LO - 1 < b, "lambda")
    check(
        F(".04196") < T_LO / (2 * (1 + RHO_HI)) and T_HI / (2 * (1 + RHO_LO)) < ell,
        "quadratic",
    )
    check(T_LO * (1 + RHO_LO) / 2 > F(".1413"), "linear")
    check(
        F(".04196") * F(".32") / 2 > F(".0067") and ell * F(".70") / 2 < F(".0147"),
        "kappa",
    )
    check(b * b * F(2, 7) < F(".00146"), "Cauchy term")
    check(2 * (1 - F("1.274") * b) ** 2 - F(".00292") > F("1.64"), "coefficient of D")
    for k in (F(".0067"), F(".0147")):
        check(
            -a + (ell + k) * (2 * b * F("2.274") + b * b) - F("1.64") * k < -F(".066"),
            "D margin",
        )
        for z, low, gain in [
            (F("2.274"), F("1.103"), F(".00028")),
            (F("1.2"), F("1.259"), F(".00044")),
        ]:
            check(
                1 + 6 * a + 4 * a * a - (2 * b + 4 * b * b) * z + a * a * z * z > low,
                "quadratic factor",
            )
            check(
                F(".1413") * (F(".044") - ell + k * (low - 1 - F(".088") * (1 + b)))
                > gain,
                "angular margin",
            )

    delta = F(".000302")
    check(4 / PI_LO < F("1.274") and PI ** 2 / (2 * N**2) < delta, "angular ranges")
    check(F(".308") * (F(".063") - delta) ** 2 > F(".001209220"), "far region")
    check(
        2 * delta * (1 + F(".088") * F(".275")) + 4 * delta * F(".066") < F(".000710"),
        "far rounding",
    )
    check(F("3.152") * PI**2 / 8 < F("4.1") and 2 * PI / N < F(".063"), "interpolation")


def psi_lower(c):
    s = F(isqrt(max(0, 2 * Q * (Q - int(c) - 2))), Q)
    return F(66, 1000) * s * s - F(308, 1000) * (s * s - max(0, s - F(63, 1000)) ** 2)


def initial_table(cos):
    """Backward maximization for the reward G - .056 (1 - cos u)."""
    x = np.arange(N)[None, :]
    z = np.arange(N)[:, None]
    cost = cos[x] + cos[(x + z) % N] - Q - cos[z] - (56 * (Q - cos[x]) + 500) // 1000

    def children(table):
        a, b = table[:-1], table[1:]
        c = np.roll(a, -1, axis=1)
        h = np.empty((N, N), dtype=np.int64)
        h[::2, ::2] = a
        h[::2, 1::2] = (a + c + 1) // 2
        h[1::2, ::2] = (a + b + 1) // 2
        h[1::2, 1::2] = (b + c + 1) // 2
        h += cost
        out = np.maximum(h[:, :M], h[:, M:])
        v = table[-1]
        last = np.stack((v, (v + np.roll(v, -1) + 1) // 2), axis=1).ravel() + cost[0]
        pair = np.vstack((out, np.maximum(last[:M], last[M:])))
        return pair[: M + 1], pair[M:]

    table = np.zeros((M + 1, M), dtype=np.int64)
    for _ in range(40):
        a, b = children(table)
        table = np.maximum(table, np.maximum(a, b))
    tables = [table]
    for _ in range(4):
        tables = [child for v in tables for child in children(v)]
    table = np.concatenate([v[:-1] for v in tables])
    table += (Q - cos[::2] + 50) // 100
    table[:, 0] = 0
    return (table + reflect(table) + 1) // 2


def angular_candidate():
    """Adjust a trial table using a few coefficient directions.

    These iterations are used to produce a witness only. The verifier
    recomputes the bounds on the full grid and covers all coefficients.
    """
    cos = cosine_grid()
    sine = np.roll(cos, N // 4)
    table = initial_table(cos)
    data = table.ravel()
    left, right, j, swap = indices()
    rows = np.arange(ROWS)
    x = np.arange(N)[None, :]
    y = (rows[:, None] + x) % N
    reward = cos[x] + cos[y] - Q - cos[(rows % N)[:, None]]
    cap = np.array(
        [int(Q * (psi_lower(c) - margin(i))) - 50 for i, c in enumerate(cos)]
    )
    cap[0] = 0

    def differences():
        return (data[left] + data[right] + 1) // 2 + reward - data[j]

    def clip(n):
        for _ in range(n):
            d = differences() - cap
            d[:, 0] = 0
            mask = d > 0
            if not mask.any():
                break
            e = d[mask]
            k, a, b = j[mask], left[mask], right[mask]

            def count(idx):
                return np.bincount(idx, minlength=data.size)

            adjustment = np.zeros_like(data)
            np.add.at(adjustment, k, 2 * e)
            np.add.at(adjustment, a, -e)
            np.add.at(adjustment, b, -e)
            denom = np.maximum(14, 5 * (2 * count(k) + count(a) + count(b)))
            change = ((5 * adjustment + denom // 2) // denom).reshape(table.shape)
            change[:, 0] = 0
            table[:] += (change + reflect(change) + 1) // 2

    def search(direction):
        d = differences()
        e = data[j] - data[swap]
        v = np.array(direction, dtype=np.int64) * (Q // 100)
        for _ in range(3):
            a, b, c, f = v

            def linear(re, im):
                return (66 * re * cos + 24 * im * sine) // (500 * Q)

            H = (
                d
                + linear(a, b)[x]
                + linear(c, f)[y]
                + 44 * (a + c - Q) * (cos[x] + cos[y] - Q) // (500 * Q)
            )
            base = (
                66 * (Q * Q + a * a + c * c)
                + 24 * (b * b + f * f)
                + 44 * (a + c - Q) ** 2
            ) // (1000 * Q)
            t, lo, hi = 0, 0, 256
            for _ in range(8):
                values = 256 * H + t * e
                k = values.argmax(axis=1)
                delta = e[rows, k].sum()
                if t == 0 and delta >= 0:
                    break
                if delta >= 0:
                    hi = t
                else:
                    lo = t
                t = (hi + lo) // 2
            score = int(values[rows, k].sum()) // (256 * ROWS) - base
            m = (rows + k) % N
            means = np.array([cos[k].sum(), sine[k].sum(), cos[m].sum(), sine[m].sum()])
            v = (v * ROWS + 4 * means) // (5 * ROWS)
        return score, k, t

    def adjust(k, t, excess):
        def count(idx):
            return np.bincount(idx[rows, k], minlength=data.size)

        g = 128 * (count(left) + count(right)) - (256 - t) * count(j) - t * count(swap)
        g = g.reshape(table.shape)
        g = g + reflect(g)
        g[:, 0] = 0
        denom = 5 * int((g * g).sum())
        if denom:
            factor = 7 * 512 * ROWS * excess
            check(abs(factor) * int(abs(g).max()) + denom < 2**63, "table search range")
            table[:] += (-g * factor + denom // 2) // denom

    starts = [
        (16, 0, 80, -5),
        (13, 0, 85, 4),
        (20, 5, 78, -5),
        (5, 0, 95, 0),
        (0, 0, 86, -6),
        (0, 0, 95, 0),
        (0, 15, 80, 10),
        (-38, 0, 52, 0),
        (62, 0, -61, 0),
        (0, 40, 0, 40),
        (0, 0, 100, 0),
        (64, 10, -57, 10),
        (34, 0, 71, 0),
        (20, 0, 80, 0),
        (50, 50, 20, 50),
        (65, 50, 0, 0),
        (50, 0, 50, 0),
        (10, 30, 70, -30),
        (80, 40, 0, 10),
        (70, 60, 0, -5),
        (50, 70, 0, 20),
    ]
    target = -5800
    clip(300)
    for _ in range(35):
        for direction in starts:
            score, k, t = search(direction)
            if score > target:
                adjust(k, t, score - target)
        clip(12)
    clip(800)
    return table


def check_angular():
    """Verify the near inequality, then the quadratic bound on the far region."""
    D, E, cos = grid_bounds(angular_candidate())
    for i in range(1, N):
        check(
            F(int(D[:, i].max()), Q) + margin(i) + F(20, Q) <= psi_lower(cos[i]),
            ("near", i),
        )

    idx = (np.arange(N)[None, :] + np.arange(ROWS)[:, None]) % N
    sine = np.roll(cos, N // 4)

    @lru_cache(None)
    def contribution(a, b):
        return ((66 * a * cos + 24 * b * sine) // (500 * S)).astype(np.int32)

    cache = {}

    def values(v, required):
        """Upper bound at v. Any choice of the terminal mixture is valid."""
        a, b, c, d = v
        if b < 0 or (b == 0 and d < 0):
            b, d = -b, -d
        key = (a, b, c, d)
        if cache.get(key, 10**9) <= required:
            return cache[key]
        H = (
            D
            + contribution(a, b)
            + contribution(c, d)[idx]
            + ((44 * (a + c - S) * (cos[None, :] + cos[idx] - Q)) // (500 * S)).astype(
                np.int32
            )
        )
        base = (
            66000 * (S * S + a * a + c * c)
            + 24000 * (b * b + d * d)
            + 44000 * (a + c - S) ** 2
        ) // (S * S)
        best, pos = 10**9, 0
        for h in [32, 16, 8, 4, 2, 1]:
            for t in range(0, 129, 32) if h == 32 else (pos - h, pos + h):
                if not 0 <= t <= 128:
                    continue
                G = H + ((t * E + 127) // 128)
                val = int(G.max(axis=1).sum(dtype=np.int64))
                score = (val + ROWS - 1) // ROWS - base + 10
                if score < best:
                    best, pos = score, t
                if best <= required:
                    cache[key] = best
                    return best
        cache[key] = best
        return best

    def quadratic(v):
        """Quadratic about e1, in units 1/(1000*S**2)."""
        a, b, c, d = v
        return (
            66 * ((a - S) ** 2 + c * c) + 24 * (b * b + d * d) + 44 * (a + c - S) ** 2
        )

    def cover(lo, h):
        hi = [v + h for v in lo]
        # Every coordinate interval lies to one side of zero.
        if sum(min(v * v, w * w) for v, w in zip(lo, hi)) > S * S:
            return 0
        box = list(product(*zip(lo, hi)))
        mx = max(map(quadratic, box))
        if mx * 10**6 <= 1209220 * S * S:
            return 0
        need = -710 - (88000 * h * h + S * S - 1) // (S * S)
        if all(values(z, need) <= need for z in box):
            return 1
        if h <= 2 and mx * 10**6 < 7000000 * S * S:

            def req(z):
                return 1209 - 710 - (1000 * quadratic(z) + S * S - 1) // (S * S)

            if all(values(z, req(z)) <= req(z) for z in box):
                return 1
        check(h > 1, ("unverified cube", lo))
        return sum(cover(z, h // 2) for z in product(*[(v, v + h // 2) for v in lo]))

    leaves = sum(cover(z, S) for z in product((-S, 0), (0,), (-S, 0), (-S, 0)))
    check((leaves, len(cache)) == (7968, 14812), "angular counts")

    print(
        "Angular check passed", leaves, "cubes and", len(cache), "corners", flush=True
    )


def check_quiet():
    """Verify a potential for the absolute argument of the atom product."""
    n, scale = 4096, 10**8
    radius = F(".37")
    check(U_LO * (radius / 8 - (radius / 8) ** 3 / 6) > 1 - U_LO, "upper angle")
    check((F(".3") + PI / (2 * n)) / 8 < (1 - U_HI) / U_HI, "lower angle")
    check(970 * PI_LO / (2 * n) > radius, "all angle cells")
    check(PI**30 / factorial(30) + PI - PI_LO < 1 / F(scale), "trig truncation")
    interp = F("1.414") * (PI / (2 * n)) ** 2 / 8
    check(
        interp < F("1e-6") * (F(".3") ** 2 / 2 - F(".3") ** 4 / 24),
        "loss between vertices",
    )
    check(
        2 * F(".413699") * ((1 + F("2e-7") * (1 - U_LO) / U_LO) ** 8 - 1) < F("7e-8"),
        "cutoff",
    )

    def trig(x):
        return int(
            scale * sum((-1) ** j * x ** (2 * j) / factorial(2 * j) for j in range(15))
        )

    def modulus(i):
        x = i * PI / (16 * n)
        c = F(trig(x) - 2, scale)
        y = i * PI_LO / (16 * n)
        s = y - y**3 / 6
        v = (1 - U_LO) ** 2 - (U_LO * s) ** 2
        if v < 0:
            return scale  # outside the feasible angular interval
        w = F(isqrt(int(scale**2 * v)) + 1, scale)
        check(U_LO * c > w, "positive lower radius")
        return int(scale * (U_LO * c - w) ** 8)

    cos = np.array([trig(i * PI / (2 * n)) for i in range(2 * n + 1)], dtype=np.int64)
    mag = np.array([modulus(i) for i in range(970)], dtype=np.int64)
    check(
        mag.min() > 0 and mag.max() <= scale and abs(cos).max() <= scale, "signed grid"
    )
    g = np.empty_like(cos)
    for i in range(2 * n + 1):
        w = np.maximum(0, i - 1 - np.arange(len(mag)))
        g[i] = np.min(mag * (scale - np.minimum(scale, cos[w] + 2)) // scale)
    reward = g - (4137 * (scale - cos + 2) + 9999) // 10000
    reward[0] = 0
    B = np.zeros(n + 1, dtype=np.int64)
    j = np.arange(2 * n + 1)

    def left():
        check(abs(B).max() <= 3 * scale, "signed potential range")
        return reward + (B[j // 2] + B[(j + 1) // 2]) // 2

    for _ in range(30):
        values = left()
        B = np.minimum(B, np.minimum(values[: n + 1], values[::-1][: n + 1]))
    check(np.all(left() >= B[np.minimum(j, 2 * n - j)]), "signed potential")
    print("Quiet-event check passed", int(B[0]), int(B.min()), flush=True)


def check_spectrum():
    """Three multiplier tests and the final bound in each row of the theorem."""
    rows = [
        # Kernel, alpha, gain, slack in ten-thousandths, target in millionths.
        ("E", 3543, 8340, 3230, 842896),
        ("E", 3913, 5638, 3590, 843019),
        ("B", 3542, 8340, 3202, 842887),
        ("B", 3912, 5638, 3560, 843009),
        ("E", 5000, 0, 4670, 843386),
        ("E", 5544, -1990, 5230, 843578),
        ("W", 3880, 8340, 5483, 843663),
        ("W", 4184, 5638, 5918, 843811),
        ("K", 4009, 8340, 6717, 844083),
    ]
    check(F(".834") - 8 / (3 * PI_LO**2) > F(".5638"), "lower interval gain")
    z = F(".2873")
    v = 2 * (F(".637") * z * (1 - z * z) - F(".834") * z * z)
    slope = 2 * (F(".637") * (1 - 3 * z * z) - 2 * F(".834") * z)
    check(max(v - z * slope, v + (1 - z) * slope) < F(".199"), "lower rank loss")

    n = 12000
    for kernel in "EBWK":
        coef = []
        for k in range(61):
            z = F(2 ** (k + 1) - 1, k + 1)
            factor = dict(
                E=F(2 + 2**k, 3), B=F(634 + 366 * 2**k, 1000), W=z, K=F(1)
            )[kernel]
            coef.append(z * factor * (-1) ** (k // 2) / (n**k * factorial(k)))
        D = lcm(*(v.denominator for v in coef))
        h = [int(v * D) for v in coef]

        def poly(coeff, i):
            v = 0
            for a in coeff[::-1]:
                v = v * i * i + a
            return v

        grid = [(poly(h[::2], i), i * poly(h[1::2], i)) for i in range(4 * n + 1)]
        check(F(16**61, factorial(61)) < F(1, 10**9), "Taylor error")
        for f, a, g, d, cap in rows:
            if kernel != f:
                continue
            for x, y, z in (
                (10000, 2 * a, 0),
                (10000, 20000 - 2 * a, a * g),
                (10000 - 2 * a, 20000 - 2 * a, 0),
            ):
                top = max((x * D - y * r) ** 2 + (y * t) ** 2 for r, t in grid)
                limit = 10000 + d + F(z, 10000)
                err = y * (F(3, 2 * n) + F(1, 10**9) + F(6, 100000))
                check(
                    limit > err and top < (D * (limit - err)) ** 2,
                    ("small frequencies", kernel, a),
                )
                tail = F(417, 1000) if kernel in "EB" else F(1, 2)
                check(abs(x) + y * tail < limit, ("tail", kernel, a))
            result = (1 + RHO_HI) ** 2 / 4 + F(d, 80000) * (1 - RHO_LO) ** 2
            check(result + F(".0000003") < F(cap, 1000000), ("final bound", kernel, a))
            print("Spectrum passed", kernel, a, d, cap, flush=True)


if __name__ == "__main__":
    check_constants()
    check_spectrum()
    check_quiet()
    check_angular()
