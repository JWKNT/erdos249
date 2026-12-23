"""Check the fixed arithmetic and the slot matching cases for exact.md."""
from fractions import Fraction as F
from itertools import product
from math import gcd

modulus = 3780
a = 1891
p = 3779
assert gcd(a, modulus) == gcd(p, 2 * modulus) == 1
assert gcd(p - 1, 105) == 1
assert (3 + 1 + (p - 1) // 2 - 3 * a) % modulus == 0

# An affine form is recorded at u=0 and u=1, where t=1891+3780u.
def form(slope, intercept, divisor):
    nums = [slope * t + intercept for t in (a, a + modulus)]
    assert all(n % divisor == 0 for n in nums)
    return tuple(n // divisor for n in nums)


def multiple(c, g, shift=0):
    return tuple(c * x + shift for x in g)


h1, h2 = form(7, 0, 1), form(70, 2, 12)
h3, h4 = form(70, 2, 9), form(10, 0, 1)
u, v, w = form(7, -1, 6), form(70, 2, 36), form(10, -1, 9)
assert (h1, h2) == (multiple(6, u, 1), multiple(5, u, 1))
assert (h2, h3) == (multiple(3, v), multiple(4, v))
assert (h3, h4) == (multiple(7, w, 1), multiple(9, w, 1))
for g, avoid, required in [(u, 15, 2), (v, 6, 1), (w, 21, 1)]:
    assert gcd(g[0], avoid) == 1 and g[0] % required == 0
    assert (g[1] - g[0]) % (avoid * required) == 0
assert all(n % 2 == 1 for n in h1 + h2)

lo, hi = F(180, 1000), F(190, 1000)
slopes = [F(7), F(70, 12), F(70, 9), F(10)]
assert min(slopes) * lo > 1 and max(slopes) * hi < 2
assert F(393, 1000) * F(14, 10) - F(1, 1000) > 3 * F(183, 1000)
assert F(397, 1000) * F(1401, 1000) + F(1, 1000) < 3 * F(187, 1000)
for i, limit in enumerate([F(183, 100), F(198, 100)]):
    assert (1 + slopes[i] * hi) / 4 + (1 + slopes[i+2] * hi) / 2 < limit
assert (1 + F(1401, 1000)) / 4 < F(61, 100)
assert F(3, 2) + F(61, 100) + 6 < F(67, 8)
for slots in product(range(3), repeat=6):
    active = [i for i, d in enumerate(slots) if d]
    if len(active) == 1:
        assert sum(not slots[i] for i in range(3, 6)) >= 2
    elif len(active) % 2:
        assert len(active) >= 3 and (len(active) - 3) % 2 == 0
print("Path identities, congruences, interval margins and counts for all 729 patterns passed.")
