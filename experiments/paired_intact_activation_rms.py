"""Exact covering certificates for paired-intact-activation-rms.md."""

from fractions import Fraction
from itertools import product
from math import comb, prod


def signature_counts(numerator, denominator):
    """Integer masses for the four capped line sums of a 2-by-2 array."""
    masses = {}
    for cells in product(range(3), repeat=4):
        a, b, c, d = cells
        signature = tuple(min(2, n) for n in (a+b, c+d, a+c, b+d))
        hits = sum(cells)
        count = prod(comb(2, n) for n in cells)
        weight = numerator**hits * (denominator-numerator)**(8-hits)
        masses[signature] = masses.get(signature, 0) + count*weight
    if sum(masses.values()) != denominator**8 or len(masses) != 35:
        raise ArithmeticError("Incorrect signature masses")
    return masses


def incompatible(s, t):
    return any(x+y == 1 for x, y in zip(s, t))


def candidates(vertices):
    """Bron-Kerbosch search. The bound only needs valid sets, not maximality."""
    adjacent = [{j for j, v in enumerate(vertices) if incompatible(u, v)}
                for u in vertices]

    def visit(chosen, remaining, excluded):
        if not remaining and not excluded:
            yield tuple(sorted(chosen))
            return
        pivot = min(remaining | excluded, key=lambda i: (-len(adjacent[i] & remaining), i))
        for v in sorted(remaining - adjacent[pivot]):
            yield from visit(chosen | {v}, remaining & adjacent[v], excluded & adjacent[v])
            remaining.remove(v)
            excluded.add(v)

    return list(visit(set(), set(range(len(vertices))), set()))


def certificate(masses, total, rounds=2000):
    """Find a multiset cover and evaluate the weighted Bessel bound exactly."""
    vertices = sorted(masses)
    weights = [masses[s] for s in vertices]
    choices = candidates(vertices)
    for clique in choices:
        if any(not incompatible(vertices[i], vertices[j])
               for i in clique for j in clique if i != j):
            raise ArithmeticError("Incompatible-set test failed")

    degrees = [0]*len(vertices)
    for _ in range(rounds):
        # Prioritize uncovered vertices, then the drop in the inverse-degree sum.
        gain = [w*w // (d*(d+1)) if d else total**2 + w
                for w, d in zip(weights, degrees)]
        chosen = max(choices, key=lambda clique: sum(gain[i] for i in clique))
        for i in chosen:
            degrees[i] += 1

    if min(degrees) < 1:
        raise ArithmeticError("Uncovered signature")
    return rounds*sum(Fraction(w*w, d) for w, d in zip(weights, degrees))/total**2


def verify():
    full = certificate(signature_counts(9, 50), 50**8)
    if not full < Fraction(170534, 10**6) < Fraction(413, 1000)**2:
        raise ArithmeticError("Full Bessel bound failed")

    masses = signature_counts(277, 1000)
    total = 1000**8
    selected = {s: w for s, w in masses.items() if 1 in s}
    restricted = certificate(selected, total)
    if not restricted < Fraction(169617, 10**6) < Fraction(412, 1000)**2:
        raise ArithmeticError("Restricted Bessel bound failed")
    a = Fraction(masses[(0, 0, 0, 0)], total)
    c = 1 - Fraction(sum(selected.values()), total)
    if not c < Fraction(18592, 10**5) or not c - Fraction(3, 10)*a < Fraction(1636, 10**4):
        raise ArithmeticError("Remaining masses too large")
    if not Fraction(413, 1000) < Fraction(643, 1000)**2:
        raise ArithmeticError("RMS conversion failed")
    if not 1 - Fraction(413, 1000)/Fraction(65, 100)**2 > Fraction(22, 1000):
        raise ArithmeticError("Start fraction too small")
    print("Full squared bound", full*10**9 // 1, "in units of 1e-9, rounded down")
    print("Restricted squared bound", restricted*10**9 // 1, "in the same units")
    print("Mass with no line sum one", c)


if __name__ == "__main__":
    verify()
