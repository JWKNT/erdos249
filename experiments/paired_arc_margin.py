"""Exact arc, potential margin and weight checks for paired-intact-two-edges.md.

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
cover = set()
bounds = []
for line in Path(__file__).with_suffix(".csv").read_text().splitlines():
    mode, lo, hi, a, b, *weights, w = map(int, line.split(","))
    assert 0 <= mode < len(offsets) and 256 <= lo < hi <= W and 0 <= a < b <= N // 2
    assert 0 <= w <= 3 * H and (mode == 6 or w == 0)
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
            + w * W * (C[(x + 512) % N] - 13 * S // 100)
            + (W - t) * max(B[x - i] for i in range(a, b + 1))
            for x in range(N)
        )
        moments = sum(h * 4 ** (i % 4) for i, h in enumerate(weights))
        error = F(5 * ((2 * W - t) * moments + W * w), N * N * W * H)
        bounds.append(F(vertex, W * H * S) + error)
for mode, lo, hi, a, b in [
    (0, 256, 296, 464, 512),
    (1, 256, 296, 192, 256),
    (6, 296, 512, 0, 512),
    *((i, 256, 296, 0, 96) for i in range(2, 6)),
]:
    assert all((mode, w, i) in cover for w in range(lo, hi) for i in range(a, b))
assert len(bounds) == 124 and max(bounds) < F(".1964")
print("Rectangles", len(bounds) // 2, "upper bound", float(max(bounds)))

# Relative arc from the mixed projection and absolute dominant projection.
s = F(296, 512)
ratio = F(".13") * (1 - s) / (F(".197") + s * F(".13"))
y = pi * F(".565")
assert sum((-y * y) ** k / factorial(2 * k) for k in range(13)) < -ratio
assert F(".565") + F(1, 26) + F(2, 104) < F(5, 8)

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
n = 4 * N
assert 6 * S * N * 16 * 3 * n < 2**62
i = np.arange(n)[:, None]
j = np.arange(n)[None, :]
# Sum the bilinear interpolants on the common refined grid.
sums = np.zeros((n, n), dtype=np.int64)
for h in (1, 2, 4):
    x, y = h * i, h * j
    for a, b in product(range(2), repeat=2):
        sums += (
            grid[(x // 4 + a) % N, (y // 4 + b) % N]
            * abs(x % 4 + 4 * a - 4)
            * abs(y % 4 + 4 * b - 4)
        )
# Evaluate the column minima for all triples of enlarged arcs.
m = 26
ok = [
    ((h * np.arange(n)[None, :] - np.arange(m)[:, None] * (n // m)) % n <= 5 * n // 8)
    for h in (1, 2, 4)
]
best = 2**62
for a, b, c0 in product(range(m), repeat=3):
    mask = ok[0][a] & ok[1][b] & ok[2][c0]
    if mask.any():
        best = min(best, int(sums[mask].min(axis=0).sum()))
bound = F(best, 16 * 3 * n * S * N)
print("Three-advance minimum margin", float(bound))
assert bound > F(".07519")
p = F(".834989")
assert F(".6573") - (1 - p) * F(".075") < F(".6453")
assert F(".835") * F(".331") + F(".166") * F("1.71") < F(".6453")
assert F(".83498887") - F(".6378") > F(".197")
for b, c, p in [(".6455", ".6262", ".24788"), (".6575", ".6378", ".25248")]:
    b, c, p = map(F, (b, c, p))
    g = F("2.5252")
    assert (F("5.13") - g) * p > b
    assert c - F(".0001") - g * p > F(".0001")
assert F("4.58") * F(".5513") < F("2.5252")
