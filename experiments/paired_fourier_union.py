"""Rational certificate for paired-intact-fourier-union.md."""

from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions.")

# Enclose rho and its square root.
p, P = F(".83498887"), F(".83498888")
b, B = F(".91377725"), F(".91377726")
assert b * b < p < P < B * B
lo = 2 * sum(F(1, 3**j * j) for j in range(1, 22, 2))
hi = lo + F(9, 4 * 23 * 3**23)


def expneg(x, n):
    return sum((-x) ** j / factorial(j) for j in range(n + 1))


assert p < expneg(1 / (8 * lo), 11) and expneg(1 / (8 * hi), 12) < P

# Section 6. Check both endpoints of each interval in the dominant weight.
k = F("1.14")
A = F(".86165")
D = F(".83784")
h = p * ((1 + b) / 2 - P)
H = P * ((1 + B) / 2 - p)
m = (1 + p) / 2 - P * P - 2 * H
M = (1 + P) / 2 - p * p - 2 * h
assert min(h, m) > 0
for j in range(20):
    r = F(1, 2) + F(2 * j + 1, 80)
    e = r * r + (1 - r) ** 2
    a = r * (1 - r)
    u, v = (e * r - a) / (e * e - a * a), (e - a * r) / (e * e - a * a)
    assert u >= 0 and v > 0
    assert 1 - k * (u + v) * (1 - p) / 2 + min(0, k * u - 1 / (k * v)) * (
        1 + B
    ) ** 2 / 2 > F(".07")
    assert 1 - (u + v) * (1 - b) / b > F(".79")
    assert p - k * H * (u + v) - M > 0
    for l in [r - F(1, 80), r + F(1, 80)]:
        q = 1 - l
        R = (q * u) ** 2 + (l * u + q * v) ** 2 + (l * v) ** 2
        n = 1 + k * k * H * R + M * (l * l + q * q)
        c = P - k * h * (l * u + v) - m * l
        assert 2 * A - c > 0 and (2 * A - c) ** 2 > n
        n = 1 + (1 - b) / b * R
        c = P - b * (1 - B) * (l * u + v)
        assert 2 * D - c > 0 and (2 * D - c) ** 2 > P * n

J = F(".86094")
assert 1 - k * (1 - p) - (1 + B) ** 2 / (4 * k) > F(".008")
assert p - 2 * k * H - M / 2 > 0
n, c = 1 + 2 * k * k * H + 3 * M / 8, P - 2 * k * h - m / 2
assert 2 * J - c > 0 and (2 * J - c) ** 2 > n


# pi lower and upper from the two arctangent expansions.
def atan(x):
    return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(12))


pi = F("3.1415926")
assert pi < 4 * (atan(F(1, 2)) + atan(F(1, 3))) < F("3.1415927") - F(1, 10**8)
assert 4 * (F(1, 2) ** 25 + F(1, 3) ** 25) / 25 < F(1, 10**8)


def upper(x):
    return sum((-1) ** j * x ** (2 * j) / factorial(2 * j) for j in range(11))


# Section 4. Three-time test.
assert 4 * F("3.1415927") ** 2 * (862 + 4 * 62 + 16 * 76) / 1000 < 100
y = upper(pi * F(".44"))
assert F(".11") ** 2 + (1 - F(".11") ** 2) * y * y < F(".2243") ** 2
n = 1088
K = 10**8
c = [1 + int(K * upper(2 * pi * min(i, n - i) / n)) for i in range(n)]
f = [862 * c[i] + 62 * c[2 * i % n] + 76 * c[4 * i % n] for i in range(n)]
mx = max(
    l * f[i] + (1000 - l) * f[(i - j) % n]
    for i in range(n)
    for j in range(7 * n // 17, 480)
    for l in (500, 555)
)
assert F(479, n) > F(".44")
z = F(mx, K * 10**6) + F(200, 8 * n * n)
assert z < F(".2243")
l = F(".555")
a = F(".2243")
z0 = F("1.11677")
assert z0 * z0 < l / (1 - l)
assert (1 - 2 * a * z0) ** 2 - 2 * a * a * (2 * l - 1) / (1 - l) < a
print("Three-time upper", float(z))
# Sections 4-5. Equal mixture.
assert upper(pi * F(7, 17)) < F(".274")
assert upper(pi * F(".4")) < F(".31")
assert F(".156") > F(".1868") * P
for t, cuts in [
    (F(".156"), (".156", ".25", ".27", ".273", ".274")),
    (F(".1868"), ("0", ".31")),
]:
    for lo, hi in zip(cuts, cuts[1:]):
        l, r = F(lo), F(hi)
        q = (1 - t / (1 - 2 * l * l)) / 2
        v = (1 - t / (1 - 8 * l * l + 8 * l**4)) / 8
        assert t > r * q and (t - r * q) ** 2 * (1 - q) > v * (r - t) ** 2

# Section 7. The comparison functions are affine on each branch.
g = F(".8256")
t = F(".82562")
r = F(".7396")
assert p - A * (1 - r) > g * r and p - t * r > F(".2243")
assert p - t * F(".4") > D * F(".6")
assert P * F(".4") < F(".36")
print("Simultaneous coefficient", float(g))
slope = (p - F(".156")) / (1 - F(".156") / J)
assert slope > F(".829245")
print("Joint crossover lower bound", float(slope))

# Section 8. The stronger threshold is proved in Inverse Sign.
c = F(".20816")
t = F(".826496")
assert (p - c) / (1 - c / A) > t
assert p - F(".60") * D > F(".40") * t
print("Improved simultaneous coefficient", 0.82649)
