"""Rational checks for paired-intact-scan-cap.md. Run with assertions enabled."""

from fractions import Fraction as F
from math import factorial, comb
from functools import lru_cache

# 1000 M, 100 c, common denominator, two rows of numerators.
rows = [
    (2521, 7257, 20000, [1920, 2600, 500, 110], [0, 400, 360, 160]),
    (2130, 5189, 20000, [2800, 2600, 300, 100], [200, 800, 100, 160]),
    (1561, 2343, 20000, [5260, 1830, 140, 65], [800, 1560, 120, 60]),
    (1284, 1400, 20000, [6800, 1060, 220, 25], [3000, 780, 300, -40]),
    (1183, 1051, 20000, [7480, 700, 200, 40], [4400, 500, 0, 0]),
    (1083, 742, 20000, [8160, 440, 80, 80], [6400, 0, 0, 0]),
    (
        1752,
        3177,
        10000000,
        [2134394, 1073605, 46457, 40169, 6597, 3302],
        [308134, 696743, -1656, -3545, 3661, -1077],
    ),
]


def polynomial(M, c, H, a, b):
    assert H % 1000 == 0
    assert sum(i * (2 << j) for j, i in enumerate(a)) == H
    assert sum(i * i for i in a + b) * c <= 200 * H**2

    def add(x, y, k=1):
        z = x + [0] * max(0, len(y) - len(x))
        for j, u in enumerate(y):
            z[j] += k * u
        return z

    def mul(x, y):
        z = [0] * (len(x) + len(y) - 1)
        for i, v in enumerate(x):
            for j, w in enumerate(y):
                z[i + j] += v * w
        return z

    def div(x):
        for i in range(1, len(x)):
            x[i] += x[i - 1]
        assert x.pop() == 0
        return x

    T, U, C, S = [0, 1], [1], [-H, H], [H]
    for i, j in zip(a, b):
        T, U = add([-1], mul(T, T), 2), mul([2], mul(T, U))
        C = add(C, add([1], T, -1), j)
        S = add(S, U, -i)
    C, S = div(C), div(S)
    P = add([(M * H // 1000) ** 2], add(mul(C, C), mul([1, 0, -1], mul(S, S))), -1)
    n = len(P) - 1
    # Coefficients of P(2x-1) on [0,1].
    r = [
        sum(P[j] * comb(j, i) * (-1) ** (j - i) for j in range(i, n + 1)) * 2**i
        for i in range(n + 1)
    ]
    r = [v * (factorial(i) * factorial(n - i)) for i, v in enumerate(r)]
    s = [sum(comb(i, j) * r[j] for j in range(i + 1)) for i in range(n + 1)]

    def check(v, d=0):
        if min(v) >= 0:
            return
        assert d < 24 and min(v[0], v[-1]) >= 0
        a, b = [], []
        for i in range(n + 1):
            a.append(v[0] << (n - i))
            b.append(v[-1] << (n - i))
            v = [p + q for p, q in zip(v, v[1:])]
        check(a, d + 1)
        check(b[::-1], d + 1)

    check(s)


L, k, H, B, z, X, Y, c0 = map(
    F, [".398", ".25485", "5.2", "1.04", "1.05025", ".6846", ".3154", ".24542"]
)
triangles = [
    (1, F(".42"), F(".07505")),
    (-1, F("1.25"), F(".03004")),
    (-1, F("1.07"), F(".01346")),
]
width = F(".055")
h = sum(c for _, _, c in triangles)
assert h == F(".11855")
assert 4 * sum(c * d for _, d, c in triangles) < F(".335")
assert 6 * sum(c * (d * d + width * width / 3) for _, d, c in triangles) < F(".455")


@lru_cache(maxsize=None)
def trig(x):
    assert 0 <= x <= 60
    x = x / 64
    C = sum((-x * x) ** j / factorial(2 * j) for j in range(12))
    S = sum((-x * x) ** j / factorial(2 * j + 1) for j in range(12))
    for _ in range(6):
        C, S = (F(v * 10**15 // 1, 10**15) for v in (2 * C * C - 1, C * S))
    return C, S


def spectral():
    for j in range(4001):
        t = F(j, 100)
        S = trig(t / 2)[1]
        R = trig(3 * t / 2)[0] * S
        Z = trig(width * t)[1]
        Z2 = trig(2 * width * t)[1]
        T = 0
        for sign, d, c in triangles:
            C = trig(d * t)[0]
            T += c * (2 * sign * C * Z - (2 * C * C - 1) * Z2)
        a = k - B * B * T / (1 + T / H)
        for m in [1, F("-.36")]:
            assert (1 - 2 * a) * (1 + 2 * L) + 2 * (a + L) * m * R - m * m * S * S > F(
                ".00027"
            ), j
    print("spectral passed")


def local(N):
    for j in range(N):
        t, b = F(j, N), F(j + 1, N)
        R = F(".274") / max(1 - 2 * b, F(".274"))
        W = max(F(c, 100) * max(0, 1 - b * (1 + F(m, 1000))) ** 2 for m, c, *_ in rows)
        A = k - L * (1 - z) ** 2 - c0
        V = 2 * X * t - 2 * k + 2 * L * (z - 1) * (1 - 2 * b)
        C = Y * W - X * ((1 - t) ** 2 + b * b) + k - L * max((1 - 2 * t) ** 2, (1 - 2 * b) ** 2)
        r0 = (B - 1) / B
        for a, v, c, l, r in [
            (A - H * (B - 1) ** 2, V + 2 * H * B * (B - 1), C - H * B * B, 0, r0),
            (A, V, C, r0, R),
        ]:
            assert a + v * l + c * l * l > 0 and a + v * r + c * r * r > 0, (
                j,
                float(a + v * r + c * r * r),
            )
            if v + 2 * c * l < 0 < v + 2 * c * r:
                assert 4 * a * c > v * v, (j, float(a - v * v / (4 * c)))
    print("local passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for row in rows:
        polynomial(*row)
    print("polynomials passed")
    spectral()
    local(24000)
    a = F(1, 3)
    log_lo = 2 * sum(a**j / j for j in range(1, 32, 2))
    log_hi = log_lo + 2 * a**33 / (33 * (1 - a * a))

    def exp_sum(y, n):
        return sum(y**j / factorial(j) for j in range(n))

    assert F(".83498887288") < exp_sum(-1 / (8 * log_lo), 14)
    assert exp_sum(-1 / (8 * log_hi), 15) < F(".83498887289")
    p = F(".83498888")
    q = 1 - p
    val = (1 + p * p) / 2 - q * q * (c0 - h) / 2 + p * q * F(".0036")
    assert val < F(".847371982")
    print("upper", float(val))
    p = F(".83498887288")
    q = 1 - F(".83498887289")
    lo, hi = F("1.5811388300"), F("1.5811388301")
    assert lo * lo < F("2.5") < hi * hi
    model = (
        p
        + q * q * (2 - hi)
        + F(".0035704") ** 2 / (2 * hi) * ((p + (lo - 1) * q) ** 2 + (p + (2 - hi) * q) ** 2)
    )
    assert model > F(".84640069")
    print("model", float(model))
