"""Integer upper and lower bounds used in paired-intact-fixed-prefix.md."""

from fractions import Fraction
from math import factorial

import numpy as np


def verify_coverage():
    """Downward-rounded sum over largest-prime exponent bins."""
    n = 100000
    total = 0
    for s in range(50005, n):
        y = 100005 - s
        numerator = 8 * (n - y) ** 2
        denominator = (
            numerator + 4 * y * y if 4 * y <= n else 5 * n * n - 4 * y * y
        )
        total += 10**16 * numerator // (denominator * (s + 1))
    assert total > 5646 * 10**12
    print("Directed coverage lower bound", total / 10**16)


def atan(x):
    return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(20))


def upper_cosines(N, Q):
    """Q times cosine on a circular grid, rounded upward."""
    pi = Fraction(3141592653589793, 10**15)
    approx = 16 * atan(Fraction(1, 5)) - 4 * atan(Fraction(1, 239))
    assert abs(pi - approx) < Fraction(1, 10**15)
    assert Fraction(22, 7) ** 32 / factorial(32) + Fraction(4, 10**15) < Fraction(1, Q)

    def upper(j):
        x = 2 * pi * min(j, N - j) / N
        c = sum((-1) ** k * x ** (2 * k) / factorial(2 * k) for k in range(16))
        return (Q * c).__floor__() + 2

    table = np.array([upper(j) for j in range(N)], dtype=np.int32)
    assert max(abs(table)) < 2 * Q
    return table


def verify_references():
    n, N, Q, K = 6, 1024, 10**6, 1024
    C = upper_cosines(N, Q)
    x = np.arange(N)
    p = (x[None, :] - x[: N // 2 + 1, None]) % N
    shifted = [C[p * 2**k % N] for k in range(n)]
    ordinary = [C[x * 2**k % N] for k in range(n)]
    scores = np.zeros(2 ** (n + 1), dtype=np.int64)
    for word in range(1 << n):
        bits = [(word >> i) & 1 for i in range(n + 1)]
        total = 0
        for label in (0, 1):
            values = sum(ordinary[k] for k in range(n) if bits[k] == label)
            values = values + sum(shifted[k] for k in range(n) if bits[k + 1] == label)
            total = total + np.broadcast_to(values, p.shape).max(axis=1)
        # The other half of the grid is obtained by negating both variables.
        score = 2 * total.sum(dtype=np.int64) - total[0] - total[-1]
        scores[word] = scores[-word - 1] = score

    # Words encode earliest bits first, in increasing order of significance.
    best = np.zeros(2**n, dtype=np.int64)
    for _ in range(K):
        best = (np.tile(best, 2) + scores).reshape(-1, 2).max(axis=1)
    value = Fraction(int(best.max()), K * 2 * n * Q * N)
    error = Fraction(3 * sum(4**k for k in range(n)), 4 * n * N * N) * Fraction(22, 7) ** 2
    assert value < Fraction(722517, 10**6)
    assert error < Fraction(1608, 10**6)
    assert value + error < Fraction(725, 1000)
    print("Window bound including interpolation", float(value + error))


if __name__ == "__main__":
    verify_coverage()
    verify_references()
