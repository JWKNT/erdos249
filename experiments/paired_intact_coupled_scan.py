"""Rational checks for paired-intact-coupled-scan.md. From the repository root run
python3 -B experiments/paired_intact_coupled_scan.py
"""

from fractions import Fraction as F
from math import factorial
from functools import lru_cache

L, k, H, B, Y, c0 = map(F, [".398", ".25485", "5.2", "1.04", ".3154", ".24542"])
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
        U = 0
        for sign, d, c in triangles:
            C = trig(d * t)[0]
            E = (2 * C * C - 1) * Z2
            T += c * (2 * sign * C * Z - E)
            U += c * (F("1.054") * C * Z - F(".054") * E if d == F("1.25") else E)

        for m, V, cost in [(1, T, 0), (-1, U, F(".13")), (F("-.74"), U, 0)]:
            a = k - B * B * V / (1 + V / H) - cost
            assert (1 - 2 * a) * (1 + 2 * L) + 2 * (a + L) * m * R - m * m * S * S > F(
                ".00027"
            ), j
    print("spectral passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    spectral()
    p = F(".83498888")
    q = 1 - p
    val = (1 + p * p) / 2 - q * q * (c0 - h) / 2 + p * q * F(".0036")
    assert val < F(".847371982")
    print("upper", float(val))
    p0 = F(".83498887")
    q0 = 1 - p0
    r = F(".05369")
    mu = F("2.92")
    l = F("1.16")
    assert (l - mu / 4) ** 2 <= l * (l - 1)
    assert F(".13") * l * (q0 / r - 1) < Y
    cost = F(".13") * mu * F("3.2") * p / (r * (1 - r / p))
    assert Y * q / 2 > F(".026")
    for b, c in [(".5", ".40"), (".21", ".02")]:
        assert p0**2 - Y * p * q0 / 2 - cost * q0 * q0 / (4 * F(b)) > F(c)
    assert p0**2 - Y * p * q0 / 2 > F(".675")
    assert (1+p*p)/2 + p*q0*F(".0035997") < F(".849100")
