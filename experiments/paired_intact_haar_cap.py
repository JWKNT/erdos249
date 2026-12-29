"""Integer certificates for paired-intact-haar-cap.md.

Run from the repository root with NumPy and assertions enabled.
"""

from fractions import Fraction as F
from math import factorial

import numpy as np


PI = F("3.141592653589793238462643383279")


def check_pi():
    def atan_bounds(x):
        lower = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(30))
        return lower, lower + x**61 / 61

    a, b = atan_bounds(F(1, 5))
    c, d = atan_bounds(F(1, 239))
    assert PI < 16 * a - 4 * d < 16 * b - 4 * c < PI + F(1, 10**30)
    assert (PI + F(1, 10**30)) ** 48 / factorial(48) < F(1, 10**36)


def lower():
    Q = 1 << 30
    N = 1 << 15
    H = [
        54,
        11,
        35,
        39,
        52,
        24,
        19,
        49,
        55,
        14,
        29,
        47,
        43,
        32,
        14,
        52,
        55,
        11,
        34,
        41,
        49,
        27,
        15,
        53,
        50,
        18,
        25,
        51,
        39,
        35,
        11,
        54,
    ]
    k = np.arange(N, dtype=np.int64)
    p = k // 512
    u = k % 512
    l = u >= 256
    h = np.array(H + H[::-1])[p]
    change = np.where(
        p % 2 == 0, (u >= 256) & (u < 256 + h), (u < 256) & (u >= 256 - h)
    )
    ar = br = np.full(N, Q, dtype=np.int64)
    ai = bi = np.zeros(N, dtype=np.int64)

    def avg(x):
        return np.tile((x[::2] + x[1::2]) // 2, 2)

    for j in range(36, 0, -1):
        t = PI / 2 ** (j - 1)

        def coef(d):
            return int(
                Q
                * sum(
                    (-1) ** m * t ** (2 * m + d) / factorial(2 * m + d)
                    for m in range(24)
                )
            )

        c, s = coef(0), coef(1)
        a, b, f, g = map(avg, (ar, ai, br, bi))
        ar = np.where(change, np.where(l, f, (c * f + s * g) // Q), a)
        ai = np.where(change, np.where(l, g, (c * g - s * f) // Q), b)
        br = np.where(
            change, (c * a - s * b) // Q, np.where(l, (c * f - s * g) // Q, f)
        )
        bi = np.where(
            change, (c * b + s * a) // Q, np.where(l, (c * g + s * f) // Q, g)
        )
        assert max(abs(y).max() for y in (ar, ai, br, bi)) < Q + 1000
    total = int((ar + br).sum()) - N * Q
    assert total == 125637022188
    assert F(total, N * Q) - F(400, Q) > F(".0035704")
    print("Lower certificate", total)


def upper():
    R, J, T, Q = 256, 10, 24, 1 << 25
    N = 2 * R
    M = R << J

    def unit(k):
        t = PI * min(k, N - k) / R
        return int(
            Q
            * sum(
                (-1) ** (j + 1) * t ** (2 * j) / factorial(2 * j) for j in range(1, 24)
            )
        )

    D = np.array([unit(k) for k in range(N)], dtype=np.int32)
    z = np.arange(N)
    C = D[None, :] + D[(z[:, None] - z[None, :]) % N] - D[:, None]

    def expand(H):
        n = len(H) - 1
        P = np.empty((2 * n, N), dtype=np.int32)
        L = H[:-1]
        T = H[1:]
        P[::2, ::2] = L
        P[1::2, ::2] = (L + T) // 2
        P[::2, 1::2] = (L + np.roll(L, -1, 1)) // 2
        P[1::2, 1::2] = (L + np.roll(T, -1, 1)) // 2
        return P

    def rows(P, i):
        h = P[np.arange(i, i + R + 1) % M]
        a = expand(h) + C
        return np.minimum(a[:, :R], a[:, R:])

    P = np.zeros((M, R), dtype=np.int32)
    for t in range(T):
        assert abs(P).max() <= 12 * Q
        H = np.empty_like(P)
        for i in range(0, M // 2, R):
            a = rows(P, i)
            b = rows(P, i + M // 2)
            H[2 * i : 2 * i + N] = np.minimum(a - a[:, 0:1], b - b[:, 0:1])
        P = H
    assert abs(P).max() <= 12 * Q
    total = 0
    for i in range(0, M, R):
        j = 2 * i % M
        U = rows(P, i) - P[j : j + N]
        total += int(U.min(axis=1).sum(dtype=np.int64))
    assert total == -63057339682
    d = (PI + F(1, 10**30)) ** 2 / (3 * N * N)
    b = 8 * F(8, 7) / (N**3 * (1 - F(1, N * N)) ** 2)
    bound = (
        1
        - F(total, 2 * M * Q)
        + F(7, Q)
        + b
        + 16 / (5 * PI) * (d - 8 * (1 - d) / (3 * N * N))
    ) / (1 - d)
    assert bound < F("1.0035997")
    print("Upper certificate", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_pi()
    lower()
    upper()
