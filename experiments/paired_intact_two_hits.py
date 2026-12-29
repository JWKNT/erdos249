"""Integer certificate for paired-intact-two-hits.md §7.

Run with NumPy from the repository root using
    python3 -B experiments/paired_intact_two_hits.py
"""

from fractions import Fraction as F
from math import factorial

import numpy as np


Q = 1 << 24
R = 32
N = 2 * R
J = 7
M = R << J
K = 2048
pi = F("3.141592653589793238462643383279")
assert K % N == 0


def cos_table():
    def atan_bounds(x):
        lower = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(30))
        return lower, lower + x**61 / 61

    a, b = atan_bounds(F(1, 5))
    c, d = atan_bounds(F(1, 239))
    assert pi < 16 * a - 4 * d < 16 * b - 4 * c < pi + F(1, 10**30)
    assert (pi + F(1, 10**30)) ** 48 / factorial(48) < F(1, 10**36)

    def unit(k):
        t = pi * 2 * k / K
        return int(
            Q * sum((-1) ** j * t ** (2 * j) / factorial(2 * j) for j in range(24))
        )

    return np.array([unit(min(k, K - k)) for k in range(K)], dtype=np.int64)


def one(D, a):
    # The last pass bounds all fine-grid values of P + cost - P after doubling.
    C = np.roll(D, a * K // N)
    P = np.zeros(K // 2, dtype=np.int64)

    def iterate(P):
        T = np.empty(K, dtype=np.int64)
        T[::2] = P
        T[1::2] = (P + np.roll(P, -1)) // 2
        L = T + C
        return np.maximum(L[: K // 2], L[K // 2 :])

    for _ in range(40):
        P = iterate(P)
        P -= P.max()
        assert abs(P).max() <= 100 * Q
    return int((iterate(P) - P).max())


def two(D, a, b):
    # In (u,z) coordinates the displayed cost uses w=2**J u and z.
    z = np.arange(N)
    C = D[(z[None, :] - a) % N] + D[(z[:, None] - z[None, :] - b) % N]

    def iterate(P):
        T = np.empty((2 * M, N), dtype=np.int64)
        L = np.roll(P, -1, 0)
        T[::2, ::2] = P
        T[1::2, ::2] = (P + L) // 2
        T[::2, 1::2] = (P + np.roll(P, -1, 1)) // 2
        # Interpolate along the diagonal where w-z is constant.
        T[1::2, 1::2] = (P + np.roll(L, -1, 1)) // 2
        T.reshape((-1, N, N))[:] += C
        return np.maximum(T[:, :R], T[:, R:])

    P = np.zeros((M, R), dtype=np.int64)
    for _ in range(20):
        T = iterate(P)
        T = T - T[:, 0:1]
        P = np.maximum(T[:M], T[M:])
        assert abs(P).max() <= 100 * Q
    return int((iterate(P) - np.tile(P, (2, 1))).max(axis=1).sum())


def main():
    D = cos_table()
    scalars = [one(D, j) for j in range(N // 2 + 1)]
    peak = F(0)
    checks = 0
    for a in range(N // 2 + 1):
        for b in range(-a, a + 1):
            s = F(scalars[a] + scalars[abs(b)] + 6, Q) + F(10, K * K)
            h = F(1274, 1000)
            if s + h > F(3022, 1000):
                h = F(two(D[:: K // N], a, b), 2 * M * Q) + F(5, Q) + F(10, N * N)
                checks += 1
            peak = max(peak, s + h)
    bound = peak / (4 * (1 - F(5, N * N)))
    print(checks, peak, float(bound))
    assert checks == 50 and peak == F(415189744061, 137438953472)
    assert bound < F(7562, 10000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
