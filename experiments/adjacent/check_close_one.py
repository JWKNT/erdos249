"""Verify close_one.tsv with integer arithmetic. Pass --all for the large scans."""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import namedtuple
from csv import reader
from functools import cache
from math import gcd, isqrt
from pathlib import Path

SCALE = 1 << 32
REM = 1 << 26  # s_(n+96) < 2^26 for all indices in the experiment
Row = namedtuple("Row", "j max_gap height under_one under_1_j delta32 p gap A B K")
COEFFS = [(a, b) for a in (1, 3) for b in range(1, 4) if gcd(a, b) == 1]


@cache
def phi(n):
    result = n
    for p in range(2, isqrt(n) + 1):
        if p*p > n:
            break
        if n % p == 0:
            result -= result // p
            while n % p == 0:
                n //= p
    return result if n == 1 else result - result // n


def tail96(n):
    return sum((phi(n+j)//2) << (96-j) for j in range(1, 97))


def scaled(t):
    # Either the scanner's longer truncated sum or the true tail has this floor.
    assert t >> 64 == (t + REM) >> 64
    return t >> 64


def check_witness(r):
    x, i = 1 << r.j, r.p - r.gap
    assert 24*x <= 10*i < 10*r.p <= 27*x
    assert r.gap <= r.max_gap and (r.A, r.B) in COEFFS
    assert max(r.A, r.B) <= r.height
    assert r.p % 4 == 3 and phi(r.p) == r.p - 1 and phi(i) % 4 == 0
    u, v = r.p - r.K, i - r.K
    assert x <= r.K <= 21*x//20 and r.K+3 <= v < u <= 2*r.K+2
    assert u % 4 == 3 and phi(u) == u - 1 and phi(v) % 4 == 0
    for a, b in ((r.p, i), (u, v)):
        assert (r.A*phi(a) - r.B*phi(b)) % 4 == 2
    t, z = tail96(r.p), tail96(i)
    assert r.delta32 == abs(r.A*scaled(t) - r.B*scaled(z))
    assert abs(abs(r.A*t-r.B*z) - (r.delta32 << 64)) + 6*REM < 6 << 64
    assert r.under_one >= r.under_1_j >= 0
    assert bool(r.under_one) == (r.delta32 + 6 < SCALE)
    assert bool(r.under_1_j) == (r.j*(r.delta32 + 6) < SCALE)


def small_pairs(lo, hi, width):
    # Exhaust all available gaps starting from the left endpoint.
    tails = {i: tail96(i) for i in range(lo, hi+1)}
    primes = {p for p in tails if p % 4 == 3 and phi(p) == p-1}
    for i, v in tails.items():
        if phi(i) % 4:
            continue
        for p in range(i+1, min(hi, i+width)+1):
            if p in primes:
                for a, b in COEFFS:
                    yield p-i, a, b, tails[p], v


def totients(lo, stop):
    # Segmented factorization for the optional larger scans.
    rest = list(range(lo, stop))
    values = rest.copy()
    for p in range(2, isqrt(stop-1)+1):
        if phi(p) != p-1:
            continue
        for i in range(-lo % p, stop-lo, p):
            values[i] -= values[i] // p
            while rest[i] % p == 0:
                rest[i] //= p
    for i, factor in enumerate(rest):
        if factor > 1:
            values[i] -= values[i] // factor
    return values


def large_pairs(lo, hi, width):
    # A measured error >4 cannot affect a count or a reported minimum.
    # Use a sorted window twice the gap cap, then enforce the actual gap.
    span = width * 256
    limit = 4*SCALE
    for start in range(lo, hi+1, span):
        left, stop = max(lo, start-width), min(hi+1, start+span)
        f = totients(left, stop+96)
        # Direct 96-term integer sum rolled FORWARDS, without rounding.
        t = sum((f[j]//2) << (96-j) for j in range(1, 97))
        tails = [t]
        for i in range(1, stop-left):
            t = 2*t - ((f[i]//2) << 96) + f[i+96]//2
            tails.append(t)
        floors = [scaled(t) for t in tails]
        for begin in range(start-left, stop-left, width):
            end = min(begin+width, stop-left)
            ordered = sorted((floors[i], i) for i in range(max(0, begin-width), end)
                             if f[i] % 4 == 0)
            for p in range(begin, end):
                if (left+p) % 4 != 3 or f[p] != left+p-1:
                    continue
                for a, b in COEFFS:
                    target = a*floors[p]
                    low = bisect_left(ordered, ((target-limit+b-1)//b, -1))
                    high = bisect_right(ordered, ((target+limit)//b, end))
                    for _, i in ordered[low:high]:
                        if 1 <= p-i <= width:
                            yield p-i, a, b, tails[p], tails[i]


def exhaust(j, rows):
    x = 1 << j
    lo, hi = (24*x+9)//10, 27*x//10
    # Track the two best distinct candidates to certify the true minimum.
    best = {key: (5*SCALE, 5*SCALE) for key in rows}
    gaps = {key: ([], []) for key in rows}
    pairs = small_pairs if j <= 16 else large_pairs
    for gap, a, b, u, v in pairs(lo, hi, j*j):
        delta = abs(a*scaled(u) - b*scaled(v))
        if delta > 4*SCALE:
            continue
        num = abs(a*u - b*v)
        hit = []
        for factor in (1, j):
            yes = factor*(delta+6) < SCALE
            # Certify these counts even for the actual infinite tails.
            if yes:
                assert factor*(num+6*REM) < 1 << 96
            else:
                assert factor*(num-6*REM) >= 1 << 96
            hit.append(yes)
        for key in rows:
            if gap > key[0] or max(a, b) > key[1]:
                continue
            first, second = best[key]
            best[key] = (delta, first) if delta < first else (first, min(delta, second))
            for found, group in zip(hit, gaps[key]):
                if found:
                    group.append(gap)
    for key, r in rows.items():
        first, second = best[key]
        assert first == r.delta32 and first+12 < min(second, 4*SCALE)
        assert tuple(map(len, gaps[key])) == (r.under_one, r.under_1_j)
    return gaps


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="extend the exhaustive check to j=25")
    args = parser.parse_args()
    with Path(__file__).with_name("close_one.tsv").open() as file:
        table = reader(file, delimiter="\t")
        assert tuple(next(table)) == Row._fields
        data = [Row(*map(int, row)) for row in table]
    assert [(r.j, r.max_gap, r.height) for r in data] == [
        (j, cap, h) for j in range(11, 26) for cap in (j, j*j) for h in (1, 2, 3)]
    for row in data:
        check_witness(row)
    print("All 90 witnesses, error bounds and both parities verified.", flush=True)

    last = 25 if args.all else 16
    for j in range(11, last+1):
        rows = {(r.max_gap, r.height): r for r in data if r.j == j}
        gaps = exhaust(j, rows)
        minima = [tuple(min(group, default=None) for group in gaps[j*j, h])
                  for h in (1, 2, 3)]
        print(f"j={j}: minimum gaps (<1, <1/j) for heights 1, 2, 3: {minima}", flush=True)
    print(f"Exhaustive minima and counts agree through X=2^{last}.")


if __name__ == "__main__":
    main()
