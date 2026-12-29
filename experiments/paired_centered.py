"""Verify the joint gain with centered grades.

Run with --direct to check just the 1.6672 result using the standard library.
The full check also verifies the angular profile using NumPy.
"""

import argparse
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import factorial

den = 10**14
K0 = F("1.0432")
height = F(".036")
width = F(".045")
delta = F(".00273")
scale = F("3.39464")

# Probability beta of the quiet atom in one raw column.
ln = sum(F(2, (2 * i + 1) * 3 ** (2 * i + 1)) for i in range(25))


def expm(x, n):
    return sum((-x) ** j / factorial(j) for j in range(n + 1))


L = 10**16
bl = F(int(L * expm(1 / (16 * ln), 17)), L)
bh = F(1 + int(L * expm(1 / (16 * (ln + F(1, 3**50))), 18)), L)
assert bl > F(".91") and bl < bh < 1


def check_profile(k, width, height, center=F(".45")):
    """Bound the residual at each fine vertex using integer arithmetic."""
    import numpy as np
    import paired_intact_transfer as lib

    lib.M = M = 512
    lib.N = N = 2 * M
    K = lib.K
    assert K == 10**9
    assert __debug__
    lib.series_bounds()
    c = lib.cos_table()
    assert np.max(np.abs(c)) <= K + 2

    def lower(j):
        t = F(min(j, N - j), N)
        dist = abs(t - center) + F(1, N)
        return int(K * height * max(F(0), 1 - (dist / width) ** 2))

    h = np.array([lower(j) for j in range(N)], dtype=np.int64)
    assert h.max() < 5 * 10**7
    j = np.arange(N)
    r = c[(j[:, None] - j[None, :]) % N] - c[None, :]
    r -= k.numerator * (K - c[:, None]) // k.denominator
    r -= h[None, :] * (K - c[:, None]) // K
    r += 7 + (30 * K + M * M - 1) // (M * M)
    r[0] = 0
    v = np.zeros((M, M), dtype=np.int64)
    for n in range(70):
        assert np.max(v) <= 2 * K
        v = np.maximum(v, (lib.interpolate_upper(v) + r).reshape(2, M, 2, M).max(axis=(0, 2)))
    assert np.max(v) <= 2 * K
    assert np.all(v[0] == 0)
    assert np.all(r + lib.interpolate_upper(v) <= v[j[:, None] % M, j[None, :] % M])
    print("k", k, "width", width, "height", height, "max", v.max())


def audit(case, target):
    """Check all grades, insertion coefficients and path allocations."""
    assert case in ("direct", "angular")
    direct = case == "direct"
    K = F("1.066") if direct else K0 + F("1.462") * delta
    nominal = K if direct else K0
    levels = [
        (1, 1),
        (1, 2),
        (2, 1),
        (2, 2),
        (2, 3),
        (3, 2),
        (3, 3),
        (0, 0),
        (0, 1),
        (0, 4),
        (1, 0),
        (4, 0),
        (4, 4),
    ]
    U = 7
    J = len(levels)
    lo = [F(0)] * J
    hi = [F(0)] * J
    for x in product(range(2), repeat=6):
        quiet = [x[k] * x[k + 1] for k in range(5)]

        def grade(k):
            if x[k] + x[k + 1] + x[k + 2] == 0:
                return 4
            value = x[k + 1] + quiet[k] * quiet[k + 1]
            if value == 2 and quiet[k - 1] * quiet[k + 2]:
                value += 1
            return value

        i = levels.index((grade(2), grade(1)))
        assert quiet[2] == (i < U)
        count = sum(x)
        lo[i] += bl**count * (1 - bh) ** (6 - count)
        hi[i] += bh**count * (1 - bl) ** (6 - count)
    assert min(lo) > F(".00005")
    data = Path(__file__).with_name(f"paired_centered_{case}.csv").read_text().splitlines()
    w, *q = ([F(int(z), den) for z in row.split(",")] for row in data[:7])
    assert len(w) == 5 and len(q) == 6
    assert all(len(t) == 2 * U and min(t) >= 0 for t in q)

    def norm(m, p):
        return sum(m[i] * w[levels[i][p]] for i in range(J))

    wlo, whi = norm(lo, 0), norm(hi, 0)
    assert wlo == norm(lo, 1) and whi == norm(hi, 1)
    assert 1 - F(1, 10**10) < wlo <= whi < 1 + F(1, 10**10)
    assert min(w) / whi > F(".58") and max(w) / wlo + (F("1.462") - nominal) / bl**2 + (
        0 if direct else F(".26")
    ) < F("4.42")
    qlo = [sum(z * lo[i // 2] for i, z in enumerate(t)) / (2 * K) for t in q]
    qhi = [sum(z * hi[i // 2] for i, z in enumerate(t)) / (2 * K) for t in q]
    assert min(qlo) > 1 - F(1, 10**10) and max(qhi) < 1 + F(1, 10**10)

    # Bound the masses of the two measures sharing one endpoint.
    surcharge = F(0)
    for i in range(0 if direct else 6):
        for p in range(2):
            t = q[i][p::2]
            cap = max(t) / (K * qlo[i])
            mean = sum(v * hi[j] for j, v in enumerate(t)) / (K * qlo[i] * bl**2)
            assert (mean + cap / 2) * height < F(".13")
            surcharge += hi[U + i] * (mean + cap / 2)
    if not direct:
        print(
            "surcharge",
            float(surcharge),
            "mean extra",
            float(surcharge * 8 * width * height / 3),
        )
    assert surcharge < F(".6311")
    assert surcharge * 8 * width * height / 3 < delta

    def edge(i, j, p):
        return 2 * (i * J + j) + p

    def decode(e):
        return e // (2 * J), (e // 2) % J, e % 2

    # Add verified nonpositive path expressions to the target.
    a = [F(0)] * (2 * J * J)
    for row in data[7:]:
        target_edge, f, g, h, c = map(int, row.split(","))
        if f < 0:
            assert c > 0 and f in (-601, -1221) and h == g
            assert 0 <= target_edge < len(a) and 0 <= g < len(a)
            i, j, p = decode(target_edge)
            l, m, t = decode(g)
            if f == -601:
                assert i == j and p == 0 and i in (l, m)
            else:
                assert (i, j, p) == (m, l, t)
            a[target_edge] += F(c, den)
            a[g] += F(f * c, 100 * den)
            continue
        edges = [target_edge, f, g, h]
        assert c > 0 and min(edges) >= 0 and max(edges) < len(a)
        i, j, p = decode(target_edge)
        v, y, r = decode(f)
        l, m, t = decode(g)
        w0, z, s = decode(h)
        assert p == r ^ t ^ s
        assert (v, y, w0, z) in ((i, l, j, m), (l, i, m, j), (i, m, l, j))
        a[target_edge] += F(c, den)
        for e in (f, g, h):
            a[e] -= F(c, den)

    # Enclose each normalized coefficient from below, allowing either sign.
    for i, j, p in product(range(J), range(J), range(2)):
        c = w[levels[i][p]] / whi if j < U else 0
        if i >= U and j < U:
            c -= q[i - U][2 * j + p] / qlo[i - U]
            assert c > 0
        lower = min(
            (c - target / scale) * x * y / 2 for x in (lo[i], hi[i]) for y in (lo[j], hi[j])
        )
        a[edge(i, j, p)] += lower
    assert min(a) > 0, (case, float(min(a)), decode(a.index(min(a))))
    print(case, len(data) - 7, "paths, minimum slack", float(min(a)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", action="store_true", help="run only the direct check")
    args = parser.parse_args()
    audit("direct", F("1.66728"))
    if not args.direct:
        check_profile(K0, width, height)
        audit("angular", F("1.6754"))
        assert F("1.6754") / (1 + delta) > F("1.67083")
        print("Normalized coefficient above 1.67083 before relative errors")
