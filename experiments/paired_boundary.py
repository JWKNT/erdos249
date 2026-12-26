"""Bracket the extremal constants in paired-boundary.md and paired-moderate.md."""
from fractions import Fraction
from math import prod
from mobius_square import mobius


def bounds(width, power=1):
    """Power one fixes the classes at 2 and 3. Power two allows all classes."""
    assert power in (1, 2)
    primes = mobius(width)[1]
    scale = ((1 << width)*prod(primes))**power
    initial = [0]+[scale >> (power*i) for i in range(1, width+1)]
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
        denom = p**power
        loss = denom - (p-1)**power
        for a in ([0] if power == 1 and p <= 3 else range(p)):
            indices = range((-a) % p or p, width+1, p)
            penalty = sum(terms[j]//denom*loss for j in indices)
            candidates.append((penalty, a, indices))
        for penalty, a, indices in sorted(candidates):
            if total-penalty <= best:
                break
            changed = terms.copy()
            for j in indices:
                assert terms[j] % denom == 0
                changed[j] -= terms[j]//denom*loss
            visit(k+1, changed, choices+(a,))

    visit(0, initial, ())
    print("width", width, "nodes", nodes, "primes", primes, "residues", record)
    low = Fraction(best, scale)
    return low, low+Fraction(1, ((1 << power)-1) << (power*width))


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
    lo, hi = bounds(40, power=2)
    print("C2", *interval(lo, hi, 22))
    assert lo >= Fraction("0.2742578644923234319264")
    assert hi <= Fraction("0.2742578644923234319265")
