"""Rational check of the two potentials used for the 5/2 adaptive estimate."""

from fractions import Fraction as F
from math import factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def atan(x):
    lo = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(20))
    return lo, lo + x**41 / 41


a, b = atan(F(1, 2))
p, q = atan(F(1, 3))
pi = F("3.14159265")
assert pi < 4 * (a + p) < 4 * (b + q) < pi + F(1, 10**8)
ln = sum(F(2, (2 * i + 1) * 3 ** (2 * i + 1)) for i in range(25))
rho = sum((-1 / (8 * ln)) ** j / factorial(j) for j in range(18))
assert rho > F(".83498887")
M = 52
N = 2 * M
slope = F("5.13")
table = Path(__file__).with_suffix(".csv").read_text().splitlines()
v, c, *w = [[F(int(z), 10**6) for z in line.split(",")] for line in table]
alpha = v.pop()
assert len(v) == len(w) == M // 2 + 1 and len(c) == M + 1
assert all(len(row) == M for row in w)


def dist(i, n):
    return min(i % n, (-i) % n)


def V(i):
    return v[dist(i, M)]


def W(i, j):
    i %= M
    if i > M // 2:
        i, j = M - i, -j
    return w[i][j % M]


def C(j):
    return c[dist(j, N)]


def d_lower(i):
    x = 2 * pi * dist(i, N) / N
    return 1 - sum((-1) ** h * x ** (2 * h) / factorial(2 * h) for h in range(13))


d = [d_lower(i) for i in range(N)]
margin = F(3, 10**6)
for i in range(N):
    z = slope * dist(i, N) / N
    y = (V(i // 2) + V((i + 1) // 2)) / 2
    assert d[i] + alpha + y + margin >= z + V(i)
    for j in range(N):
        y = sum(W((i + a) // 2, (j + b) // 2) for a in range(2) for b in range(2)) / 4
        assert d[(i + j) % N] + C(j) + y + margin >= z + W(i, j)
clean = alpha + F(5, N**2) + margin
dirty = 1 + sum(C(j) for j in range(N)) / N + F(10, N**2) + margin
r = F(".83498887")
assert dirty > clean > 0
loss = r * clean + (1 - r) * dirty
assert loss < F(".6573")
gamma = F("2.5001")
assert slope - 4 * F(".6573") > gamma
assert F(".6254") - gamma / 4 > F(".0003")
print("Clean", float(clean), "dirty", float(dirty), "loss", float(loss))

# One circle potential on the measured angles for the simultaneous estimates.
table2 = (
    0, 2059, 2053, -318, -2451, -25900, -8375, -10870,
    -13139, -25843, -38329, -30117, -21697, -23087, -24284, -25181,
    -25900, -31666, -37270, -42613, -47812, -42527, -37119, -31494,
    -25765, -24850, -23853, -22690, -21468, -20049, -25900, -17029, -15450,
)


def value2(i):
    j = dist(i, 128)
    return F(table2[j // 2] + table2[(j + 1) // 2], 200000)


def lower2(i):
    x = 2 * pi * i / 128
    return 1 - sum((-1) ** k * x ** (2 * k) / factorial(2 * k) for k in range(13))


margin2 = min(
    lower2(i) - F("3.8") * i / 128 + F(".055") + value2(i) - value2(2 * i)
    for i in range(65)
)
assert margin2 > F(5, 128**2)
assert 3 * r / 4 > F(".626")
assert F(".055") + F("1.95") * (1 - r) < F(".3768")
assert F("1.944") * F(".19425") > F(".377")
assert (2 * F(".6255") + r - 1) / 3 > F(".3619")
assert F(".3619") - F("1.856") * F(".19426") - F(".0001") > F(".001")
print("Measured-angle minimum grid margin", float(margin2))
