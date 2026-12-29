"""Finite consistency checks for Adaptive Records and Query Cost.

These use only rational arithmetic. They illustrate calculations in the
proofs and are not required for the asymptotic results.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def check_drift():
    count = 0
    peak = 0
    for p in range(2, 101):
        for s in range((p + 1) // 2):
            # Units are ln p. Automatic next-digit reveal costs one.
            miss = min(F(2 * (s + 1), p), F(1))
            match = F(p, p - 1) + F(2, p)
            drift = (miss * (p - s - 1) + match) / (p - s) - F(2 * s, p)
            upper = F(2, p) + (F(p, p - 1) - F(2 * s, p)) / (p - s)
            assert 0 <= drift <= upper
            assert p * upper <= 3 + F(1, p - 1) <= 4
            peak = max(peak, p * drift)
            count += 1
    assert peak == 4
    return count


def probabilities(q):
    for row in product((0, 1), repeat=len(q)):
        mass = prod(p if hit else 1 - p for p, hit in zip(q, row))
        yield row, mass


def check_quadratic():
    # Avoidance at a mixed set of excluded fractions.
    q = [F(1, 3), F(1, 5), F(3, 7), F(4, 11), F(1, 13)]
    rows = list(probabilities(q))
    p0 = prod(1 - p for p in q)
    for j in range(len(q) + 1):
        a = sum(mass for row, mass in rows if sum(row) <= j)
        mean = weighted = 0
        for row, mass in rows:
            # Coefficients of prod(1 + t G_p).
            poly = [F(1)]
            for p, hit in zip(q, row):
                g = (p - hit) / (1 - p)
                poly = [x + g * y for x, y in zip(poly + [0], [0] + poly)]
            t = p0 * sum(poly[: j + 1])
            u = (t / a) ** 2
            assert 0 <= u - int(not any(row)) <= sum(row) * u
            mean += mass * u
            weighted += mass * sum(row) * u
        assert mean == p0 / a
        rhs = sum(
            p * (1 - p) * sum(m for r, m in rows if sum(r) - r[i] == j)
            for i, p in enumerate(q)
        )
        assert weighted == p0 * rhs / a**2
    return len(q) + 1


def check_cost():
    # Query Cost §4, discrete variational identity at every prefix.
    labels = [(F(2), 1), (F(1), 2), (F(1), 1), (F(1, 5), 1), (F(0), 3)]
    for j in range(len(labels) + 1):
        cost = sum(value * mass for value, mass in labels[:j])
        d = sum(mass for _, mass in labels[:j])
        test = min(
            a * d + sum(max(0, value - a) * mass for value, mass in labels)
            for a, _ in labels
        )
        assert test == cost
    return len(labels) + 1


if __name__ == "__main__":
    assert __debug__
    print("drifts", check_drift())
    print("avoidance orders", check_quadratic())
    print("query prefixes", check_cost())
