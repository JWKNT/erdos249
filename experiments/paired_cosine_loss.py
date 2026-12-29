"""Verify the two allocations for the joint signed gain against cosine loss.

Use --direct for the direct allocation alone with the standard library.
The full check adds the transfer and angular profile checks using NumPy.
"""

import argparse
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path

from paired_centered import K0, bl, bh, check_profile, height, width

den = 10**14
delta = F(".00276")
kappa = F("1.066")


def audit(case, target):
    """Check all grades, insertion coefficients and path allocations."""
    assert case in ("direct", "angular")
    direct = case == "direct"
    K = kappa if direct else K0 + F("1.462") * delta
    nominal = K if direct else K0
    assert K == (kappa if direct else F("1.04723512"))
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
    data = Path(__file__).with_name(f"paired_cosine_loss_{case}.csv").read_text().splitlines()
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
    assert surcharge < F(".635")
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
            # Assign the coefficient one uniformly among the path edges.
            length = 11 if f == -1221 else 6
            factor = (1 + (length - 1) * kappa) / length
            a[g] += F(f * c, 100 * den) * factor
            continue
        edges = [target_edge, f, g, h]
        assert c > 0 and min(edges) >= 0 and max(edges) < len(a)
        i, j, p = decode(target_edge)

        def path(x1, x2, x3):
            v, y, r = decode(x1)
            l, m, t = decode(x2)
            w0, z, s = decode(x3)
            return p == r ^ t ^ s and (v, y, w0, z) in (
                (i, l, j, m), (l, i, m, j), (i, m, l, j)
            )

        # The listed first edge can occur in any position on a physical path.
        assert any(path(*order) for order in permutations((f, g, h)))
        a[target_edge] += F(c, den)
        a[f] -= F(c, den)
        for e in (g, h):
            a[e] -= F(c, den) * kappa

    # Enclose each normalized coefficient from below, allowing either sign.
    for i, j, p in product(range(J), range(J), range(2)):
        c = w[levels[i][p]] / whi if j < U else 0
        if i >= U and j < U:
            c -= q[i - U][2 * j + p] / qlo[i - U]
            assert c > 0
        lower = min(
            (c - target) * x * y / 2 for x in (lo[i], hi[i]) for y in (lo[j], hi[j])
        )
        a[edge(i, j, p)] += lower
    assert min(a) > F(2, 10**10), (case, float(min(a)), decode(a.index(min(a))))
    print(case, len(data) - 7, "paths, minimum slack", float(min(a)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", action="store_true", help="check only the direct table")
    args = parser.parse_args()
    audit("direct", F(".483555"))
    if not args.direct:
        import paired_intact_transfer as transfer

        assert transfer.COEFF == kappa
        transfer.check()
        check_profile(K0, width, height)
        audit("angular", F(".4859"))
        assert F(".4859") / (1 + delta) > F(".4845626")
        print("Normalized angular coefficient above .4845626 before relative errors")
