"""Explicit 16 translated lists per side at the finite m=23 pair.

Run python3 -B experiments/paired_sieve_span.py from the repository root.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt

from paired_columns import output
from paired_power import PAIRS, a, check_partner, phi

Y, LENGTH = 17, 36
STEPS = [20020, 26180, 30940, 48620]
PRIMES = (3, 5, 7, 11, 13, 17)


def sieve():
    coeff = {}

    def visit(d, sign, remaining):
        if sign < 0 and d > Y:
            return
        coeff[d], coeff[2*d] = sign, -sign
        for i, p in enumerate(remaining):
            visit(d*p, -sign, remaining[:i])

    visit(1, 1, PRIMES)
    return coeff


C = sieve()
S = {sum(v): (-1)**k for k in range(5) for v in combinations(STEPS, k)}


def weight(r):
    return sum(c for d, c in C.items() if r % d == 0)


@lru_cache(None)
def value(t):
    v = 0
    for f in range(2, isqrt(t)+1):
        if t % f:
            continue
        for r in {f, t//f}:
            c = weight(r)
            if c:
                assert c > 0 and r > Y and r % 2 and t//r > 1
                v += c*phi(t//r)
    assert v == sum(c*(t//d-1) for d, c in C.items() if t % d == 0)-phi(t)
    return v


def check():
    assert len(S) == 16
    assert all(sum(3*h % d == 0 for h in STEPS) >= 2 for d in C)
    # At Y=17 the surviving odd nodes are exactly 1, the primes, and pairs.
    assert len(C) == 2*(1+6+15)
    assert all(weight(r) == 0 for r in range(2, Y+1))
    for k in range(7):
        for subset in combinations(PRIMES, k):
            d = 1
            for p in subset:
                d *= p
            assert weight(d) >= 0 and weight(2*d) == 0
    m, center, partner, K = PAIRS[-1]
    X, G = 1 << (m-1), center-partner
    g = G//3
    assert G == 3*g and 0 < g <= X//40 and g % 4 == 0
    check_partner(X, K, center, [partner], 2*a(center)+a(center+1))
    n = 4*((85*X+399)//400)
    assert n+max(S)+m+2 <= 88*X//100
    places = sorted(3*s+x for s in S for x in (0, G))
    separation = min(b-a for a, b in zip(places, places[1:]))
    assert separation > LENGTH
    hits = []
    for s in S:
        for t in (n+s, n+s+m+2):
            depth = K+3*t+2-partner
            assert depth+3 <= partner-1-K < center-1-K <= 2*depth+2
        hits.append(any(output(m, n+s+h, g, u) in (3, 4, 5)
                        for h in range(m+3) for u in (-8, -2, 1, 2, 3)))
    unit = 1 << LENGTH
    best, at = 0, 0
    results = []
    for j in range(12):
        raw = 0
        for s, sign in S.items():
            z = 3*(n+s)-3+j
            assert z+G+LENGTH+2 < 3*X
            for h in range(1, LENGTH+1):
                raw += sign*((value(z+h+G)-value(z+h)) << (LENGTH-h))
        distance = min(raw % unit, -raw % unit)
        results.append(distance)
        if distance > best:
            best, at = distance, j
    # V(t) is nonnegative and at most len(C)*t. Bound the omitted tail
    # in units of 2^(-LENGTH), and round up the phase error to one unit.
    bound = len(S)*len(C)*3*X+1
    assert len(S)*(1 << 11)*14*unit < 1024*(8**m)
    assert 4*bound < unit and 4*best > unit and any(hits)
    print("n G min-spacing size", n, G, separation, len(C))
    print("largest distance numerator j modulus no-hit-upper", best, at, unit, bound)
    print("tests above 1/4, translated starts with hits",
          sum(4*r > unit for r in results), sum(hits))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
