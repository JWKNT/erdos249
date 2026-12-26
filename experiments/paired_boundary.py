"""Bracket the extremal constant for paired-boundary.md using only integers."""
from fractions import Fraction
from math import prod
from mobius_square import mobius


def bounds(width):
    primes = mobius(width)[1]
    scale = (1 << width)*prod(primes)
    initial = [0]+[scale >> i for i in range(1, width+1)]
    best = nodes = 0
    record = ()

    def visit(k, terms, choices):
        nonlocal best, nodes, record
        nodes += 1
        total = sum(terms)
        if total <= best:
            return
        if k == len(primes):
            best = total
            record = choices
            return
        p = primes[k]
        candidates = []
        for a in ([0] if p <= 3 else range(p)):
            indices = range((-a) % p or p, width+1, p)
            penalty = sum(terms[j]//p for j in indices)
            candidates.append((penalty, a, indices))
        for penalty, a, indices in sorted(candidates):
            if total-penalty <= best:
                break
            changed = terms.copy()
            for j in indices:
                assert terms[j] % p == 0
                changed[j] -= terms[j]//p
            visit(k+1, changed, choices+(a,))

    visit(0, initial, ())
    print("width", width, "nodes", nodes, "primes", primes, "residues", record)
    low = Fraction(best, scale)
    return low, low+Fraction(1, 1 << width)


def interval(lo, hi, digits):
    m = 10**digits
    a, b = int(lo*m), -(-hi*m // 1)
    return [f"{k//m}.{k%m:0{digits}d}" for k in (a, b)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    lo, hi = bounds(52)
    print("C", *interval(lo, hi, 14))
    print("2.64 C", *interval(lo*Fraction(66, 25), hi*Fraction(66, 25), 14))
