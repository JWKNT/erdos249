#!/usr/bin/env python3
"""Integer certificate for the sharp simultaneous doubling inequality.

Run with Python 3 and NumPy. The search produces an integer table.
The verification uses just the table and exact integer and rational arithmetic.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, isqrt

import numpy as np

M = 64
N = 2 * M
ROWS = 16 * N
Q = 10**6
S = 64
LAMBDA = F(247, 2500)
KAPPA = F(1, 500000)


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def verify_constants():
    """Enclose the elementary functions by their rational series."""

    def atan(b, n):
        return sum(F((-1) ** j, (2 * j + 1) * b ** (2 * j + 1)) for j in range(n))

    lo = 16 * atan(5, 10) - 4 * atan(239, 11)
    hi = 16 * atan(5, 11) - 4 * atan(239, 10)
    pi = F(31415926536, 10**10)
    check(pi - F(1, 10**10) < lo < hi < pi, "pi bracket")
    check(pi**22 / factorial(22) + F(1, 10**10) < F(1, Q), "cosine error")
    n = 18
    loglo = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(n))
    loghi = loglo + F(9, 8) * F(2, (2 * n + 1) * 3 ** (2 * n + 1))

    def expminus(x, n):
        return sum((-x) ** j / factorial(j) for j in range(n))

    p_lo = expminus(1 / (8 * loglo), 14)
    p_hi = expminus(1 / (8 * loghi), 15)
    check(0 < p_lo < p_hi < F(1250, 1497), "atom bracket")
    check(
        F(".848603208") < (1 + p_lo**2) / 2 < (1 + p_hi**2) / 2 < F(".848603209"),
        "constant",
    )
    check(F("3.196") * pi**2 / 8 < 4 and 2 * pi**2 < 20, "triangle margins")
    check(4 * KAPPA * M * M < F(1, 10), "near stability margin")
    check(2 * pi / N < F(".28"), "zero strip")
    check(
        (1 + 2 * LAMBDA) * pi**2 / (4 * M * M) + 4 * KAPPA < F(730, Q),
        "rounding and far stability margin",
    )
    radius = F(".28") - pi**2 / N**2
    check(radius > 0 and radius**2 > 2 * F(".196") ** 2, "coefficient radius")


def cosine_grid():
    den = 10**10 * M
    f = factorial(20)
    g = f * den**20
    result = []
    for j in range(M + 1):
        x = 31415926536 * j
        u = sum(
            (-1) ** i * (f // factorial(2 * i)) * x ** (2 * i) * den ** (20 - 2 * i)
            for i in range(11)
        )
        result.append(Q * u // g)
    return np.array(result + result[-2:0:-1], dtype=np.int64)


def indices():
    """Coarse vertex indices for the two initial and two terminal values."""
    x = np.arange(N)[None, :]
    r = np.arange(ROWS)[:, None]
    j = (r % (ROWS // 2)) * M + x % M
    swap = ((-r) % (ROWS // 2)) * M + (x + r) % M
    left = (r // 2) * M + (x // 2 + (x % 2) * (r % 2)) % M
    right = (((r + 1) // 2) % (ROWS // 2)) * M + (x // 2 + (x % 2) * (1 - r % 2)) % M
    return left, right, j, swap


def reflect(table):
    return np.roll(table[::-1, ::-1], (1, 1), axis=(0, 1))


def margin(i):
    return F(205 if i in (1, N - 1) else 41, 10 * M * M)


def psi_lower(c):
    z = isqrt(max(0, 2 * Q * (Q - int(c) - 2)))
    return F(98, 1000) * max(0, F(z, Q) - F(28, 100)) ** 2


def initial_table(cos):
    """Backward maximization for the reward G - .07 (1 - cos u)."""
    x = np.arange(N)[None, :]
    z = np.arange(N)[:, None]
    cost = cos[x] + cos[(x + z) % N] - Q - cos[z] - (7 * (Q - cos[x]) + 50) // 100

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


def candidate(*, directed=False):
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
                if directed:
                    return (re * cos + im * sine) // (500 * Q)
                return (247 * (re * cos + im * sine)) // (1250 * Q)

            if directed:
                H = (d + linear(100*a + 13*c, 100*b + 13*f)[x]
                       + linear(100*c + 13*a, 100*f + 13*b)[y])
                base = (50*(Q*Q + int(v @ v)) + 13*(a*c + b*f)) // (500*Q)
            else:
                H = d + linear(a, b)[x] + linear(c, f)[y]
                base = 247 * (Q * Q + int(v @ v)) // (2500 * Q)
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
        (20, 0, 80, 0),
        (50, 50, 20, 50),
        (65, 50, 0, 0),
        (50, 0, 50, 0),
        (10, 30, 70, -30),
        (80, 40, 0, 10),
        (70, 60, 0, -5),
        (50, 70, 0, 20),
    ]
    if directed:
        starts[1:1] = [
            (0, 60, 0, 60), (25, 55, 20, 55), (45, 35, 45, 35),
            (70, 30, 20, 20), (80, 45, 0, 10), (10, 30, 70, 35),
        ]
    target = -2600 if directed else -8000
    clip(120 if directed else 300)
    for _ in range(50 if directed else 70):
        for direction in starts:
            score, k, t = search(direction)
            if score > target:
                adjust(k, t, score - target)
        clip(12)
    clip(24 if directed else 700)
    return table


def grid_bounds(table):
    """Upper bound for D and exact E at every fine vertex."""
    check(table.shape == (ROWS // 2, M) and table.dtype == np.int64, "table format")
    check(np.all((-3 * Q <= table) & (table <= 3 * Q)), "table size")
    check(np.array_equal(table, reflect(table)), "central symmetry")
    check(np.all(table[:, 0] == 0), "value at zero")
    cos = cosine_grid()
    check(np.all(abs(cos) <= Q), "cosine range")
    x = np.arange(N)[None, :]
    r = np.arange(ROWS)[:, None]
    b = table.ravel()
    left, right, j, swap = indices()
    D = (
        (b[left] + b[right] + 1) // 2
        - b[j]
        + cos[x]
        + cos[(x + r) % N]
        - Q
        - cos[r % N]
        + 6
    )
    E = b[j] - b[swap]
    check(abs(D).max() <= 11 * Q and abs(E).max() <= 6 * Q, "difference range")
    D[:, 0] = 0
    return D.astype(np.int32), E.astype(np.int32), cos


def verify_near(table):
    """Check D <= psi with the interpolation margins at every fine vertex."""
    D, E, cos = grid_bounds(table)
    for i in range(1, N):
        check(F(int(D[:, i].max()), Q) + margin(i) <= psi_lower(cos[i]), "near vertex")
    print("Near check passed", flush=True)
    return D, E, cos


def verify_far(D, E, cos, *, directed=False):
    """Cover the coefficient ball by certified rational cubes.

    The directed case in paired_intact_radial uses the whole ball
    and adds a mixed term to the quadratic. Units are 1/Q.
    """
    diagonal, mixed = (100000, 26000) if directed else (98800, 0)
    bound = 215 if directed else -730
    idx = (np.arange(N)[None, :] + np.arange(ROWS)[:, None]) % N
    sine = np.roll(cos, N // 4)

    @lru_cache(None)
    def contribution(a, b):
        if directed:
            return ((a * cos + b * sine) // (500 * S)).astype(np.int32)
        return ((247 * (a * cos + b * sine)) // (1250 * S)).astype(np.int32)

    cache = {}

    def values(v, required):
        a, b, c, d = v
        if b < 0 or (b == 0 and d < 0):
            b, d = -b, -d
        key = (a, b, c, d)
        if cache.get(key, 10**9) <= required:
            return cache[key]
        if directed:
            H = (D + contribution(100*a + 13*c, 100*b + 13*d)
                   + contribution(100*c + 13*a, 100*d + 13*b)[idx])
        else:
            H = D + contribution(a, b) + contribution(c, d)[idx]
        base = (diagonal*(S*S + a*a + b*b + c*c + d*d) + mixed*(a*c + b*d)) // (S*S)
        best = 10**9
        pos = 0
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

    corners = list(product((0, 1), repeat=4))

    def verify_box(lo, length):
        hi = [v + length for v in lo]
        if sum(min(v * v, w * w) for v, w in zip(lo, hi)) > S * S:
            return 0
        dist = sum(
            max((v - t) ** 2, (w - t) ** 2) for v, w, t in zip(lo, hi, [S, 0, 0, 0])
        )
        if not directed and 10**6 * dist <= 38416 * S * S:
            return 0
        required = bound - (diagonal * length**2 + S * S - 1) // (S * S)

        def shift(k, r):
            return tuple(v + j * r for v, j in zip(lo, k))

        if all(values(shift(k, length), required) <= required for k in corners):
            return 1
        check(length > 1, ("unverified cube", lo))
        half = length // 2
        return sum(verify_box(shift(k, half), half) for k in corners)

    leaves = sum(verify_box(lo, S) for lo in product((-S, 0), (0,), (-S, 0), (-S, 0)))
    label = "Full ball passed" if directed else "Far check passed"
    print(label, leaves, "cubes and", len(cache), "corners")


if __name__ == "__main__":
    verify_constants()
    verify_far(*verify_near(candidate()))
