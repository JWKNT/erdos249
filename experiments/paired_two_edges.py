"""Certificates for a strict quarter threshold for two directed chains."""

from fractions import Fraction as F
from math import ceil, factorial, prod
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions.")
n, N, H, scale = 320, 160, 100000, 100000000
pi = F("3.14159265")


def atan(m):
    a = sum(F((-1) ** k, (2 * k + 1) * m ** (2 * k + 1)) for k in range(20))
    return a, a + F(1, 41 * m**41)


a, b = atan(2)
c, d = atan(3)
assert pi < 4 * (a + c) < 4 * (b + d) < F("3.14159266")


def bound(i):
    x = 2 * pi * min(i, n - i) / n
    return ceil(scale * sum((-x * x) ** k / factorial(2 * k) for k in range(13)))


C = np.array([bound(i) for i in range(n)], dtype=np.int64)
assert max(abs(C)) <= scale + 1 and 8 * (scale + 1) * N * H < 2**62
grid = np.arange(n)
powers = C[(grid[None, :] * (1 << np.arange(4)[:, None])) % n]


def peaks(f, a, b):
    return f[(grid[:, None] - np.arange(a, b + 1)[None, :]) % n].max(axis=1)


def score(l, h, d, e, a, b, g, j, w):
    assert len(w) == 8 and min(w) >= 0 and sum(w) == H
    m = sum(u * 4 ** (k % 4) for k, u in enumerate(w))
    m0 = sum(u * 4**k for k, u in enumerate(w[:4]))
    L = np.array(w[:4], dtype=np.int64) @ powers
    R = np.array(w[4:], dtype=np.int64) @ powers
    D = peaks(R, d, e)
    Y, Z = peaks(L, a, b), peaks(R, g, j)
    for s in (l, h):
        value = int((s * (L + D) + (N - s) * (Y + Z)).max())
        vertex = F(value, N * H * scale)
        cost = F(5 * (2 * N * m - s * m0), N * H * n * n)
        yield vertex + cost


# Single edge if s <= 9/16. First direction is 1, second at distance >=2/5.
single = max(score(80, 90, 0, 0, 128, 160, 0, 0, [86100, 6200, 7700, 0, 0, 0, 0, 0]))
assert single < F("0.247")
print("Single edge", float(single))

# First directions at 1 and e(d), weaker directions anywhere, s >= 9/16.
# Verify the total volume of the boxes and that their interiors are disjoint.
table = Path(__file__).with_suffix(".csv").read_text().splitlines()
rows = [list(map(int, row.split(","))) for row in table]
bounds = []
outer = [90, 160, 128, 160, 0, 320, 0, 320]


def volume(box):
    return prod(b - a for a, b in zip(box[::2], box[1::2]))


for k, row in enumerate(rows):
    box = row[:8]
    assert all(outer[i] <= box[i] < box[i + 1] <= outer[i + 1] for i in range(0, 8, 2))
    for other in rows[:k]:
        assert any(
            box[i] >= other[i + 1] or other[i] >= box[i + 1] for i in range(0, 8, 2)
        )
    bounds.append(max(score(*box, row[8:])))
assert sum(volume(row[:8]) for row in rows) == volume(outer)
assert len(bounds) == 1104 and max(bounds) < F(".249962")
print("Boxes", len(bounds), "maximum", float(max(bounds)))

# Common weight constants.
rho = F(".83498887")
assert 3 * rho / 4 - F(".6262") > F("2e-6") and rho / 4 > F(".208")
assert F("1.22") ** 2 < F("1.5")
assert (1 - F(".416") * F("1.22")) ** 2 - F(".208") ** 2 < F(".208")
assert F("3.39") * rho > F("2.5021")
for row in [
    ("2.5021", "5.13", ".6575", ".25021", ".6262"),
    ("2.2051", "5.13", ".6575", ".22486", ".4961"),
    (".63955", "1", ".3527", ".97873", ".6262"),
]:
    gamma, a, loss, p, threshold = map(F, row)
    assert (a - gamma) * p > loss
    assert threshold - gamma * p - F(".0001") > F(".00004")
assert F("4.58") * F(".5463") < F("2.5021")
c, d = F(".6262"), F(".4961")
u, b = F(".8346"), F(".82876")
k = c - F(".83498") + F("4.331") / 3
linear = c - d - k - F("1.25") * u
constant = u * k - (c - d) * b
assert linear**2 - 5 * constant < 0
print("Common weights passed")
