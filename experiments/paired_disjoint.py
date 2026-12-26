"""Finite test of disjoint V lists. Run python3 -B experiments/paired_disjoint.py."""
from functools import lru_cache
from math import gcd, isqrt

from paired_columns import output
from paired_power import PAIRS, a, check_partner, phi

P, PI, H, N = 7, 210, 140, 128
TOP, UNIT = 48, 1 << 48


@lru_cache(None)
def divisor_phi(d):
    return phi(d)


def value(t):
    total = 0
    for f in range(2, isqrt(t)+1):
        if t % f:
            continue
        for d in {f, t//f}:
            if gcd(t//d, PI) == 1:
                assert 1 < d and d*P < t
                total += divisor_phi(d)
    # Check the independently computed proper-divisor sum against (2).
    smooth = t
    for p in (2, 3, 5, 7):
        if t % p == 0:
            smooth -= smooth//p
    assert total == smooth-int(gcd(t, PI) == 1)-phi(t)
    return total


def dist(v):
    return min(v % UNIT, -v % UNIT)


def check():
    m, center, partner, K = PAIRS[-1]
    X, G, j = 1 << (m-1), center-partner, 0
    g = G//3
    check_partner(X, K, center, [partner], 2*a(center)+a(center+1))
    assert G == 3*g and 0 < g <= X//40 and g % 4 == 0
    assert H % 4 == 0 and 3*H % PI == 0
    n = 4*((852*X+3999)//4000)
    starts = [0, 1, 2]+list(range(2*N, 4*N))
    labels, hits, intervals = {}, {}, []
    for ell in starts:
        x = n+ell*H
        assert x % 4 == 0 and 85*X <= 100*x and 100*(x+8) <= 88*X
        for s in (0, 8):
            depth = K+3*(x+s)+2-partner
            assert depth+3 <= partner-1-K < center-1-K <= 2*depth+2
        z = 3*x-3+j
        intervals.extend([z, z+G])
        assert z+G+TOP+2 < 3*X
        raw = 0
        for h in range(1, TOP+1):
            raw += (value(z+h+G)-value(z+h)) << (TOP-h)
            labels[ell, h] = raw
        hits[ell] = next(((s, u, y) for s in range(9)
                          for u in (-8, -2, 1, 2, 3)
                          if (y := output(m, x+s, g, u)) in (3, 4, 5)), None)
    intervals.sort()
    assert all(b-a >= TOP for a, b in zip(intervals, intervals[1:]))
    print("n G interval-count min-spacing", n, G, len(intervals),
          min(b-a for a, b in zip(intervals, intervals[1:])))
    print("references", [hits[i] for i in range(3)])
    print("remote pairs with a hit", sum(bool(hits[2*r] or hits[2*r+1])
                                         for r in range(N, 2*N)))

    def diff(ell, k):
        return labels[ell+1, k]-labels[ell, k]

    # Under avoidance, the corrected angle through TOP has at most this
    # distance from an integer in units of 2^(-TOP), by (3) and V(t)<=t.
    error = 4*((14 << (TOP+j-10-18))+3*X)
    for L in [16, m-1, m]:
        for i in (0, 1):
            observed, predicted, detects = 0, 0, 0
            for r in range(N, 2*N):
                angle = diff(2*r, L)-diff(i, m)
                full = diff(2*r, TOP)-diff(i, TOP)
                observed += dist(angle)**2
                predicted += min(UNIT//2, dist(angle-full)+error)**2
                if dist(full) > error:
                    detects += 1
                    assert hits[i] or hits[i+1] or hits[2*r] or hits[2*r+1]
            den = N*UNIT**2
            # 1-20||t||^2 <= cos(2 pi t) <= 1-8||t||^2.
            upper = den-8*observed
            lower = den-20*predicted
            assert detects == N
            if L == 22:
                assert 1000*upper <= (361 if i == 0 else 317)*den
                assert 1000*lower >= (924 if i == 0 else 921)*den
            print("L i upper-ceil/1000 lower-floor/1000 direct",
                  L, i, -((-1000*upper)//den), (1000*lower)//den, detects)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
