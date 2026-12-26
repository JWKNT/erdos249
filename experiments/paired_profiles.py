"""Exact separation of pairs of starts using one shared prime budget.

Run python3 -B experiments/paired_profiles.py from the repository root.
"""
from functools import lru_cache
from math import isqrt

from paired_columns import output
from paired_one import residual
from paired_power import PAIRS, a, check_partner, phi

M, P = 3, 37
H = 12*M
UNIT = 1 << H
PRIMES = [p for p in range(2, 4000)
          if all(p % j for j in range(2, isqrt(p)+1))]


@lru_cache(None)
def small(t):
    # t F_P(t), and t with all prime powers through P removed.
    s, r = t, t
    for p in PRIMES:
        if p > P:
            break
        if t % p == 0:
            s -= s//p
            while r % p == 0:
                r //= p
    return s, r


def budget(A, G, weights):
    # Upper bound exp(H0) by a ratio num/den, separately on each side.
    assert P > H
    num = den = 1
    start = 1 if weights[0] else 13
    assert sum(weights) != 0
    base = A if sum(weights) > 0 else A+G
    capacity = 1
    for h in range(start, H+1):
        capacity *= small(base+h)[1]
    for p in PRIMES:
        if p <= P:
            continue
        if p > capacity:
            break
        num *= p
        den *= p-1
        capacity //= p
    else:
        raise RuntimeError("Extend PRIMES")
    return num, den


def ceiling(A, G, weights):
    # All coefficients are multiplied by UNIT to remove powers of two.
    num, den = budget(A, G, weights)
    base, costs = 0, []
    for h in range(1, H+1):
        t = A+h
        factor = (weights[0]+(4096*weights[1] if h > 12 else 0)) << (H-h)
        left, right = small(t)[0], small(t+G)[0]
        base += factor*(right-left-(G if t % 2 else G//2))
        if factor:
            costs.append(factor*left if factor > 0 else -factor*right)
    margin = sum(abs(w)*(UNIT+((A+G+H+2) << (12*i)))
                 for i, w in enumerate(weights))
    # Find active count k. theta^k = den * product(costs[:k]) / num.
    costs.sort(reverse=True)
    acc, total = den, 0
    for k, c in enumerate(costs, 1):
        acc *= c
        total += c
        if k == len(costs) or costs[k]**k*num <= acc:
            # Find floor(k theta) exactly. Subtracting this instead of
            # k theta leaves the upward-rounded final bound unchanged.
            lo, hi = 0, k*c+1
            while hi-lo > 1:
                mid = (hi+lo)//2
                if mid**k*num <= k**k*acc:
                    lo = mid
                else:
                    hi = mid
            return (base+total+margin-lo+UNIT-1)//UNIT
    raise AssertionError("empty direction")


def residue(n, J, G):
    val = 0
    for h in range(-2, J+1):
        t = 3*n+h
        val = 2*val+residual(t+G)-residual(t)
    half = 1 << (J+2)
    return (val+half) % (2*half)-half


def check():
    m, center, partner, K = PAIRS[2]
    X, G, J = 1 << (m-1), center-partner, m-1
    g, D = G//3, G & -G
    assert G == 3*g and g % 4 == 0 and 0 < g <= X//40
    check_partner(X, K, center, [partner], 2*a(center)+a(center+1))
    start = 4*((85*X+399)//400)
    stop = 88*X//100-J-2-4
    assert 3*stop+12+G+J+3 < 1 << (J+2)
    kept = passes = extra = 0
    for n in range(start, stop+1, 4):
        if any((3*n+h) % D == 0 for h in range(-2, J+13)):
            continue
        kept += 1
        for step in (0, 4+J+2):
            depth = K+3*(n+step)+2-partner
            assert depth+3 <= partner-1-K < center-1-K <= 2*depth+2
        A = 3*n+J
        pair = residue(n, J, G), residue(n+4, J, G)
        directions = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]
        limits = [ceiling(A, G, w) for w in directions]
        # Check all six upper bounds against separate full-site totients,
        # including allowance for the uncomputed tail and one unit of error.
        tails = []
        for i in (0, 1):
            raw = 0
            for h in range(12*i+1, H+1):
                t = A+h
                raw = 2*raw+phi(t+G)-phi(t)-(G if t % 2 else G//2)
            tails.append(raw << (12*i))
        fails = []
        for w, limit in zip(directions, limits):
            margin = sum(abs(v)*(UNIT+((A+G+H+2) << (12*i)))
                         for i, v in enumerate(w))
            assert sum(x*y for x, y in zip(tails, w))+margin <= limit*UNIT
            fails.append(sum(x*y for x, y in zip(pair, w)) > limit)
        if any(fails):
            hit = next((s, u, y) for s in range(4+J+3)
                       for u in (-8, -2, 1, 2, 3)
                       if (y := output(m, n+s, g, u)) in (3, 4, 5))
        if any(fails[:4]):
            continue
        passes += 1
        if any(fails[4:]):
            extra += 1
            k = fails.index(True)
            print("start, residues, individual ceilings, direction, joint ceiling, hit",
                  n, pair, limits[:4], directions[k], limits[k], hit)
    assert (kept, passes, extra) == (980, 5, 2)
    print("kept, pass individual bounds, additional joint detections",
          kept, passes, extra)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
