"""Exact verification of the shared-site bounds in paired-intact-two-stars.md."""

from fractions import Fraction as F
from itertools import product
from math import ceil, factorial
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

N = 104
n = 8 * N
S = 10**8
T = 10**5
scale = 64 * S * N
assert scale == 8000 * n * T


def dist(i, m):
    return min(i % m, (-i) % m)


def atan(d):
    a = sum(F((-1) ** i, (2 * i + 1) * d ** (2 * i + 1)) for i in range(20))
    return a, a + F(1, 41 * d**41)


a, b = atan(2)
c, d = atan(3)
pi = F("3.14159265")
assert pi < 4 * (a + c) < 4 * (b + d) < F("3.14159266")


def upper(i):
    x = 2 * pi * dist(i, N) / N
    return ceil(S * sum((-x * x) ** i / factorial(2 * i) for i in range(13)))


cos = np.array([upper(i) for i in range(N)], dtype=np.int64)
assert max(abs(cos)) <= S + 1
_, offsets, *table = [
    [int(x) * 100 for x in row.split(",")]
    for row in Path(__file__).with_name("paired_adaptive.csv").read_text().splitlines()
]


def phi(i, j):
    i %= 52
    if i > 26:
        i, j = 52 - i, -j
    return table[i][j % 52]


def margin(i, j):
    y = sum(phi((i + a) // 2, (j + b) // 2) for a, b in product(range(2), repeat=2))
    assert y % 4 == 0
    value = S - int(cos[(i + j) % N]) + offsets[dist(j, N)] + 300 + y // 4 - phi(i, j)
    return value * N - 513 * S // 100 * dist(i, N)


G = np.array([[margin(i, j) for j in range(N)] for i in range(N)], dtype=np.int64)
assert 0 <= G.min() <= G.max() <= 6 * S * N
i = np.arange(N, dtype=np.int64)
k = np.arange(n, dtype=np.int64)


def corrected(line):
    coeff = list(map(int, line.split(",")))
    assert len(coeff) == 71 and sum(coeff[:4]) == T and min(coeff[:4]) >= 0
    assert max(abs(v) for v in coeff[4:-4]) <= 1500
    assert max(abs(v) for v in coeff[-4:]) <= 2 * T
    assert (6 * S * T + 63 * 1500 * (S + 1)) * N < 2**63
    A = [v * G for v in coeff[:4]]
    for h, (l, a, b) in zip(coeff[4:-4], product(range(3), range(1, 4), range(-3, 4))):
        delta = h * N * cos[(a * i[:, None] + b * i[None, :]) % N]
        A[l] += delta
        A[l + 1] -= delta

    # Bilinear interpolation after rounding each coarse value down
    U = np.zeros((n, n), dtype=np.int64)
    for l in range(4):
        x = k * (1 << l)
        coarse = A[l] // T
        assert abs(coarse).max() < 7 * N * S
        for r, s in product(range(2), repeat=2):
            ia = (x // 8 + r) % N
            ib = (x // 8 + s) % N
            wa = abs(x % 8 + 8 * r - 8)
            wb = abs(x % 8 + 8 * s - 8)
            U += wa[:, None] * wb[None, :] * coarse[ia[:, None], ib[None, :]]
    V = sum(
        8000 * h * np.minimum((k * 2**l) % n, (-k * 2**l) % n)
        for l, h in enumerate(coeff[-4:])
    )
    assert np.array_equal(U, U[(-k[:, None]) % n, (-k[None, :]) % n])
    assert np.array_equal(V, V[(-k) % n])
    return U, V, F(sum(coeff[-4:]), T)


# Four interpolants, combined weight six, then at most eight for V.
assert (6 * 7 * 4 + 8) * scale * n < 2**63
rows = Path(__file__).with_suffix(".csv").read_text().splitlines()
assert len(rows) == 2
A, V, p = corrected(rows[0])
B, W, q = corrected(rows[1])


def shared_target(d):
    return int((A + 5 * A[(k + d) % n, :] - V[d]).min(axis=0).sum())


def shared_origin(d):
    return int((B - W[(d - k) % n, None]).min(axis=0).sum())


v = F(min(map(shared_target, range(n // 2 + 1))), scale * n)
w = F(min(map(shared_origin, range(n // 2 + 1))), scale * n)
print("Shared target", v, float(v))
print("Shared origin", w, float(w))
assert p == F("3.093") and q == -F("1.2")
assert v > F(".0477") and w > F(".2831")
lower = F(".165") * (F(".0477") * (-q) + p * F(".2831")) / (-q + p * F(".165"))
assert lower > F(".08999")
assert F(".6573") - F(".165") * F(".08999") < F(".64246")
