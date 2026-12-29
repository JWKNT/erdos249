"""Exact arc, potential margin and weight checks for paired-intact-four-advances.md.

Use NumPy with assertions enabled. Float conversions only print diagnostics.
"""

from fractions import Fraction as F
from itertools import product
from math import factorial, ceil
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions.")

N, W, H, S = 1024, 512, 10**5, 10**8
pi = F("3.14159265")


def arctan(m):
    lower = sum(F((-1) ** k, (2 * k + 1) * m ** (2 * k + 1)) for k in range(20))
    return lower, lower + F(1, 41 * m**41)


a, b = arctan(2)
c, d = arctan(3)
assert pi < 4 * (a + c) < 4 * (b + d) < F("3.14160")


def upper(i, size):
    x = 2 * pi * min(i, size - i) / size
    return ceil(S * sum((-x * x) ** k / factorial(2 * k) for k in range(13)))


C = [upper(i, N) for i in range(N)]
offsets = [
    [(0, 0)],
    [(0, 0), (512, 0)],
    [(0, 512), (256, 0)],
    [(0, 512), (256, 512)],
    [(0, 512), (768, 0)],
    [(0, 512), (768, 512)],
    [(0, 0)],
]


def check(filename, offsets, required, absbound, limit):
    cover = set()
    bounds = []
    for line in Path(__file__).with_name(filename).read_text().splitlines():
        mode, lo, hi, a, b, *weights, w = map(int, line.split(","))
        assert 0 <= mode < len(offsets) and 256 <= lo < hi <= W and 0 <= a < b <= N // 2
        assert 0 <= w <= 3 * H and ((absbound and mode == 6) or w == 0)
        O = offsets[mode]
        assert len(weights) == len(O) * 4 and min(weights) >= 0 and sum(weights) == H
        cover.update((mode, s, i) for s in range(lo, hi) for i in range(a, b))
        A, B = (
            [
                sum(
                    weights[4 * j + l] * C[((x - o[i]) << l) % N]
                    for j, o in enumerate(O)
                    for l in range(4)
                )
                for x in range(N)
            ]
            for i in range(2)
        )
        for t in (lo, hi):
            vertex = max(
                t * A[x]
                + w * W * (C[(x + 512) % N] - absbound * S // 1000)
                + (W - t) * max(B[x - i] for i in range(a, b + 1))
                for x in range(N)
            )
            moments = sum(h * 4 ** (i % 4) for i, h in enumerate(weights))
            error = F(5 * ((2 * W - t) * moments + W * w), N * N * W * H)
            bounds.append(F(vertex, W * H * S) + error)
    for mode, lo, hi, a, b in required:
        assert all((mode, w, i) in cover for w in range(lo, hi) for i in range(a, b))
    print(filename, len(bounds) // 2, float(max(bounds)))
    assert max(bounds) < F(limit)


for s, k, bound, limit, arc, filename in [
    (290, 106, 260, ".184", ".611", "paired_four_advances_low.csv"),
    (296, 96, 145, ".1935", ".571", "paired_four_advances_high.csv"),
]:
    required = [
        (0, 256, s, 512 - k // 2, 512),
        (1, 256, s, 2 * k, 256),
        (6, s, 512, 0, 512),
        *((i, 256, s, 0, k) for i in range(2, 6)),
    ]
    check(filename, offsets, required, bound, limit)
    s = F(s, 512)
    c = F(bound, 1000)
    ratio = c * (1 - s) / (F(limit) + s * c)
    y = pi * F(arc)
    assert sum((-y * y) ** k / factorial(2 * k) for k in range(13)) < -ratio

offsets = offsets[:2]
required = [(0, 256, 306, 500, 512), (1, 256, 306, 184, 256), (1, 306, 512, 0, 256)]
for depth in range(1, 4):
    step = N // (2**depth)
    for r in range(step // 2, N, step):
        for b in range(0, N, step):
            required.append((len(offsets), 256, 306, 0, 184 // (2**depth)))
            offsets.append([(0, 512), (r, b)])
check("paired_four_advances_lifts.csv", offsets, required, 0, ".2033")
# Margin grid from the two-angle table in paired_adaptive.csv.

V, c, *pot = [
    [int(h) * 100 for h in r.split(",")]
    for r in (Path(__file__).parent / "paired_adaptive.csv").read_text().splitlines()
]


def dist(i, n):
    return min(i % n, (-i) % n)


def Phi(i, j):
    i %= 52
    if i > 26:
        i, j = 52 - i, -j
    return pot[i][j % 52]


N = 104
D = [S - upper(i, N) for i in range(N)]


def margin(i, j):
    y = sum(Phi((i + a) // 2, (j + b) // 2) for a in range(2) for b in range(2)) // 4
    return N * (
        D[(i + j) % N] + c[dist(j, N)] + y + 300 - Phi(i, j)
    ) - 513 * S // 100 * dist(i, N)


grid = np.array([[margin(i, j) for j in range(N)] for i in range(N)], dtype=np.int64)
assert grid.min() >= 0 and grid.max() <= 6 * S * N
n = 8 * N
lines = Path(__file__).with_name("paired_four_advances.csv").read_text().splitlines()
assert len(lines) == 2
m = 13
for line, width, target in zip(lines, [571, 611], [".1735", ".1155"]):
    w = list(map(int, line.split(",")))
    p = w[:4]
    assert sum(p) == H and min(p) >= 0 and len(w) == 67 and max(map(abs, w[4:])) <= 3750
    # Each interpolant and each subtotal has absolute value <11.
    assert (6 * H + 2 * 63 * 3750) * N * (S + 1) * 64 < 2**62
    G = np.array([v * grid for v in p], dtype=np.int64)
    i = np.arange(N)[:, None]
    j = np.arange(N)[None, :]
    T = np.array([upper(v, N) for v in range(N)])
    assert np.abs(T).max() <= S + 1
    for v, (a, b, t) in zip(w[4:], product(range(1, 4), range(-3, 4), range(3))):
        z = v * N * T[(a * i + b * j) % N]
        G[t] += z
        G[t + 1] -= z
    # Combine four bilinear interpolants in units 1/(64 H N S)
    W = np.zeros((n, n), dtype=np.int64)
    for t in range(4):
        x = 2**t * np.arange(n)[:, None]
        y = x.T
        for d, e in product(range(2), repeat=2):
            W += (
                G[t, (x // 8 + d) % N, (y // 8 + e) % N]
                * abs(x % 8 + 8 * d - 8)
                * abs(y % 8 + 8 * e - 8)
            )
    W = W // 2**32
    assert np.max(np.abs(W)) < 2**31
    W = W.astype(np.int32)
    # Minimum over any dyadic window, used for arbitrary intervals.
    tables = [W]
    while (1 << len(tables)) <= n:
        step = 1 << (len(tables) - 1)
        tables.append(np.minimum(tables[-1][step:], tables[-1][:-step]))

    def arcs(m):
        assert n % m == 0
        return [
            ((2**h * np.arange(n)[None, :] - np.arange(m)[:, None] * (n // m)) % n)
            * 1000
            <= width * n + 1000 * (n // m + 2 ** (h + 1))
            for h in range(4)
        ]

    def entry(ok, labels):
        mask = np.logical_and.reduce([a[e] for a, e in zip(ok, labels)])
        indices = np.flatnonzero(np.diff(mask, prepend=False, append=False))
        if not len(indices):
            return 2**62
        v = W[indices[0]]
        for lo, hi in zip(indices[::2], indices[1::2]):
            d = int(hi - lo).bit_length() - 1
            v = np.minimum(v, tables[d][lo])
            v = np.minimum(v, tables[d][hi - (1 << d)])
        return int(v.sum(dtype=np.int64))

    den = n * 64 * H * N * S
    threshold = int(F(target) * den / (2**32))
    best = 2**62
    splits = 0
    ok, fine = arcs(m), arcs(2 * m)
    for labels in product(range(m), repeat=4):
        v = entry(ok, labels)
        if v <= threshold:
            splits += 1
            v = min(
                entry(fine, t) for t in product(*[(2 * j, 2 * j + 1) for j in labels])
            )
        best = min(best, v)
    ans = F(best * 2**32, den)
    print(width, splits, float(ans))
    assert ans > F(target)
assert F(".835") * F(".331") + F(".1651") * F("1.71") < F(".5598")
for margin, b in [(".1735", ".6287"), (".1155", ".6383")]:
    assert F(".6573") - F(".165") * F(margin) < F(b)
for b, c, p in [
    (".56", ".6262", ".231164"),
    (".6289", ".63165", ".245682"),
    (".6385", ".6414", ".249454"),
    (".6477", ".6508", ".25308"),
]:
    b, c, p = map(F, (b, c, p))
    g = F("2.5701")
    assert (F("5.13") - g) * p > b
    assert c - F(".0001") - g * p > F(".0001")
for c, t0 in [(".63165", ".2033"), (".6414", ".1935"), (".6508", ".184")]:
    assert F(".83498887") - F(c) > F(t0)
assert F("4.58") * F(".5611") < F("2.5701")
