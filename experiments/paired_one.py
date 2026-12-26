"""Integer test of the odd proper-divisor sum on one strict gap. Run with python3 -B."""
from functools import lru_cache
from math import isqrt

from paired_columns import output
from paired_power import PAIRS, a, check_partner, phi


@lru_cache(None)
def residual(t):
    d = t & -t
    r = t//d
    assert r > 1
    total = phi(d)*sum(phi(f) for k in range(3, isqrt(r)+1, 2)
                       if r % k == 0 for f in {k, r//k})
    assert phi(t)+total == phi(d)*(r-1)
    return total


def check():
    m, i, j, K = PAIRS[2]
    X, G, g = 1 << (m-1), i-j, (i-j)//3
    D, J = G & -G, 2*m
    assert G == 3*g and g % 4 == 0 and 0 < g <= X//40
    check_partner(X, K, i, [j], 2*a(i)+a(i+1))
    start = 4*((85*X+399)//400)
    stop = 88*X//100-m-2
    unit = 1 << (J+3)
    total = kept = certified = fours = hits = 0
    best = (0, 0, 0, 0)
    for n in range(start, stop+1, 4):
        total += 1
        if any((3*n+h) % D == 0 for h in range(-2, J+1)):
            continue
        kept += 1
        for step in (0, m+2):
            depth = K+3*(n+step)+2-j
            assert depth+3 <= j-1-K < i-1-K <= 2*depth+2
        v = full = 0
        for h in range(-2, J+1):
            t = 3*n+h
            v = 2*v+residual(t+G)-residual(t)
            full = 2*full+phi(t+G)-phi(t)
        affine_tail = (2*G//3 if J % 2 else 5*G//6)
        # After J even the tail starts at an odd slot, and conversely.
        assert v+full+affine_tail == (2*G//3)*unit
        r = v % unit
        d = min(r, unit-r)
        radius = 3*n+G+J+2
        digit = output(m, n, g, 1)
        if 8*(d-radius) >= 3*unit:
            assert digit in (3, 4, 5)
            certified += 1
        if 64*(d-radius) >= 31*unit:
            assert digit == 4
            fours += 1
        hits += digit in (3, 4, 5)
        best = max(best, (d, n, r, digit))
    print("m G D J unit", m, G, D, J, unit)
    print("all kept certified certified-four full-hits", total, kept,
          certified, fours, hits)
    print("distance-numerator n residue output", *best)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
