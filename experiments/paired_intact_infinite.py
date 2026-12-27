"""Exact coefficient tests for paired-intact-infinite.md."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd, prod


@lru_cache(None)
def factors(n):
    powers = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            powers[p] = powers.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        powers[n] = 1
    return powers


@lru_cache(None)
def divisors(n):
    values = [1]
    for p, j in factors(n).items():
        values = [d * p**i for d in values for i in range(j + 1)]
    return tuple(values)


def subsets(values):
    for size in range(len(values) + 1):
        yield from combinations(values, size)


def shifted_part(n, shifts):
    """Return the integer with the local valuations of n+x."""
    powers = factors(n).copy()
    for p, t in shifts:
        powers[p] = factors(n + t).get(p, 0)
    return prod(p**j for p, j in powers.items())


def check():
    tests = positions = 0
    for R in range(2, 201):
        powers = factors(R)
        if len(powers) > 2:
            continue
        residues = {}
        for index, (p, j) in enumerate(powers.items()):
            numerator = p // 2 if index == 0 else (p + 7) // 8
            residues[p] = (R // p * numerator, p**j)
        trials = []
        for selected in subsets(powers):
            residue = sum(residues[p][0] for p in selected) % R
            shifts = [(p, -residues[p][0] % residues[p][1]) for p in selected]
            trials.append((residue, shifts, (-1)**len(selected)))
        allowed = [r for r, _, _ in trials]
        assert all(12 * ((a - b) % R) >= R for a, b in combinations(allowed, 2))
        # Use both squarefree and nonsquarefree sieves. Test all weights
        # at once by comparing the linear forms coefficient by coefficient.
        for n in range(1, 6 * R + 1):
            parts = [(shifted_part(n, shifts), sign) for _, shifts, sign in trials]
            for sieve in (1, 2, 15, 60, 210):
                observed = Counter()
                for part, sign in parts:
                    for d in divisors(part):
                        if gcd(part // d, sieve) == 1:
                            observed[d] += sign
                expected = Counter()
                for part, sign in parts:
                    for d in divisors(part):
                        if d % R == 0:
                            for ps in subsets(factors(gcd(d, sieve))):
                                expected[d // prod(ps)] += sign * (-1)**len(ps)
                assert all(observed[d] == expected[d] for d in observed.keys() | expected.keys())
                if n % R not in allowed:
                    assert not any(observed.values())
                if n % R == 0:
                    assert parts[0] == (n, 1) and all(a % R for a, _ in parts[1:])
                positions += 1
        tests += 1
    print(f"Checked {tests} moduli and {positions} position-sieve pairs.")


if __name__ == "__main__":
    check()
