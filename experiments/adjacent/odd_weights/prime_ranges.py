"""Certify the cutoff for 3p and 6p and compare the 15 free winners."""

import csv
from fractions import Fraction
from math import gcd, prod
from pathlib import Path

PRIMES = (2, 3, 5, 7, 11, 13)
Q = prod(PRIMES)
TERMS = 12
SCALE = Q << TERMS


def peak(b):
    # Exact Q times the Euler product through 13 in each class.
    factors = [Q] * Q
    for p in PRIMES:
        for i in range(0, Q, p):
            factors[i] -= factors[i] // p

    def total(u):
        value = 0
        for j in range(1, TERMS + 1):
            value = 2 * value + factors[(b * u + j) % Q]
        return value

    value, arg = max((total(u), u) for u in range(Q) if gcd(u, Q) == 1)
    print(f"b={b}, residue={arg}, sum={value}/{SCALE}")
    return Fraction(value, SCALE)


def main():
    a, b = peak(3), peak(6)
    assert Fraction(2 * 67, 3 * 71) < a
    assert a + Fraction(1, 1 << TERMS) < Fraction(2 * 69, 3 * 73)
    assert Fraction(7, 9) < b
    with Path(__file__).with_name("scan.tsv").open() as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["type"] == "free"]
    assert [int(r["j"]) for r in rows] == list(range(11, 26))
    count = [0, 0]
    for row in rows:
        i, j, w, m = (int(row[k]) for k in ("smaller_at", "larger_at", "n", "m"))
        assert abs(i - j) == 1 and i % 2 == w % 2 == 1 and m >= 2
        if i > j:
            assert 3 <= w <= 69
        else:
            assert w >= 7
        count[i < j] += 1
    print("Free winners covered by the two ranges (later odd, later even):", count)


if __name__ == "__main__":
    main()
