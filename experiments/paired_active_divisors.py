"""Exact finite checks for the active monomials in paired-active-divisors.md.

Run with python3 -B. Use the strict pair and finite H, N from section 6
of paired-disjoint.md, with the original P=23/10. The first prime tuple
of each example is a marked input in both signed positions of a comparison.
Other tuples are interpolation nodes. They need not be in the scan or in
the asymptotic short boxes. These tests make no distributional assertion.
"""
from collections import Counter
from itertools import product
from math import gcd, prod
from paired_power import PAIRS, a, check_partner, phi

M, I, J, K = PAIRS[-1]
X, G, H, N = 1 << (M-1), I-J, 140, 128
# Cofactor, slot and pairs of distinct prime values for the exposed variables.
CASES = (
    (5, 11, ((347, 349), (6257, 6263))),
    (140, 12, ((17, 19), (4561, 4567))),
    (10, 12, ((53, 59), (103, 107), (199, 211))),
    (1, 11, ((47, 43), (53, 59), (4357, 4363))),
)


def divisors(n):
    values = [1]
    p = 2
    while p*p <= n:
        if n % p == 0:
            old = values.copy()
            power = 1
            while n % p == 0:
                n //= p
                power *= p
                values.extend(v*power for v in old)
        p += 1
    if n > 1:
        values += [v*n for v in values]
    return sorted(values)


def check_scan(n, j):
    # Move the marker between the negative reference and positive remote
    # column. In either trial every active index occurs only at that site.
    offsets = [3*H*ell + side*G for ell in (0, 1, 2*N, 2*N+1) for side in (0, 1)]
    for marked in (0, 3*H*2*N):
        t = n-j-marked
        block, shift = divmod(t+3, 12)
        start = 4*block
        assert 852*X <= 1000*start <= 878*X and t == 3*start-3+shift
        for ell in (0, 1, 2*N, 2*N+1):
            x = start + H*ell
            assert x % 4 == 0 and 85*X <= 100*x and 100*(x+8) <= 88*X
            for time in (x, x+8):
                depth = K+3*time+2-J
                assert depth+3 <= J-1-K < I-1-K <= 2*depth+2
        for c, h in product(offsets, range(1, 2*M+1)):
            if (c, h) != (marked, j):
                assert gcd(n, t+c+h) < 1 << j


def selected(ps, mask):
    return prod(p for i, p in enumerate(ps) if mask >> i & 1)


def interpolate(corners, pairs):
    """Recover every coefficient in the basis of products of (p_i - 1)."""
    rows = corners.copy()
    for i, (p, q) in enumerate(pairs):
        bit = 1 << i
        for s in range(len(rows)):
            if s & bit:
                continue
            left, right = rows[s], rows[s | bit]
            diff = [y-x for x, y in zip(left, right)]
            assert all(v % (q-p) == 0 for v in diff)
            slope = [v//(q-p) for v in diff]
            rows[s] = [x-(p-1)*v for x, v in zip(left, slope)]
            rows[s | bit] = slope
    return rows


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def cube(co, j, pairs, collision=False):
    nodes = [p for pair in pairs for p in pair]
    assert len(nodes) == len(set(nodes)) and all(divisors(p) == [1, p] for p in nodes)
    assert all(co % p for p in nodes)
    threshold, full = 1 << j, (1 << len(pairs))-1
    masks = range(full+1)
    vs = [v for v in divisors(co) if v % 2]  # divisors of B_a
    b = vs[-1]
    assert all(b % (v*v) for v in vs[1:])
    assert all(phi(co//v) == phi(co//b)*phi(b//v) for v in vs)
    corners, orders = [], set()
    for corner in masks:
        ps = tuple(pair[corner >> i & 1] for i, pair in enumerate(pairs))
        n = co*prod(ps)
        if not corner:
            check_scan(n, j)
        d = {(s, v): v*selected(ps, full ^ s) for s in masks for v in vs}
        order = tuple(sorted(d, key=d.get))
        orders.add(order)
        assert [d[label] for label in order] == [z for z in divisors(n) if z % 2]
        # Compute the actual proper terms directly, including inactive ones.
        raw = {n//z: phi(z) for z in divisors(n) if 1 < z < n and (n//z) % 2}
        total = sum(raw.values())
        assert total + phi(n) == (n if n % 2 else n//2) - int(n % 2 == 1)
        active = {s for s in masks if selected(ps, s) >= threshold}
        assert 0 not in active and full in active
        assert all(s | r in active for s in active for r in masks)
        for (s, v), z in d.items():
            assert (s in active) == (n//z >= threshold) == (phi(n//z) >= threshold)
        labels = tuple(key for key in order if key[0] in active and d[key] > 1)
        assert {d[key] for key in labels} == {z for z in raw if n//z >= threshold}
        if not corner:
            keep, keys = active, labels
        assert active == keep and set(labels) == set(keys)
        corners.append([total] + [raw[d[key]] for key in keys])
    # The control also changes numerical order. Track it by factor labels.
    assert len(orders) == (2 if collision else 1)
    # Compare independent interpolation of all coordinates with (5). Include
    # the empty set, where removing the divisor one can change the constant.
    coeff = interpolate(corners, pairs)
    for s in masks:
        base = sum(phi(co//v) for v in vs if s != full or v != 1)
        base -= int(s == 0 and co == b)
        expected = [base] + [phi(co//v) if r == s else 0 for r, v in keys]
        assert coeff[s] == expected
    return keys, keep, corners, coeff


def verify_modes(co, j, pairs, counts):
    keys, active, corners, coeff = cube(co, j, pairs)
    masks = range(len(corners))
    supersets = {s: [r for r in masks if r != s and r & s == s] for s in active}
    steps = [q-p for p, q in pairs]
    # Ternary vectors include every signed difference between two masks.
    for mode in product((-1, 0, 1), repeat=len(keys)+1):
        counts["modes"] += 1
        C = [dot(row, mode) for row in coeff]
        maximal = [s for s in active if C[s] and not any(C[r] for r in supersets[s])]
        assert (not maximal) == all(u == -mode[0] for u in mode[1:])
        if not maximal:
            counts["constant cancellations"] += 1
            continue
        values = [dot(row, mode) for row in corners]
        if len({bin(s).count("1") for s in maximal}) > 1:
            counts["mixed maximal degrees"] += 1
        for s in maximal:
            degree = bin(s).count("1")
            counts[f"degree {degree}"] += 1
            assert 0 < abs(C[s]) <= 2*co
            den = (1 << j)//gcd(1 << j, C[s])
            assert 1 < den <= selected([min(pair) for pair in pairs], s)
            assert gcd(1 << j, C[s]) == gcd(1 << j, (1-2**90)*C[s])
            # Hold the other primes fixed in every possible way. The mixed
            # difference of the raw sums must have this same leading term.
            for fixed in masks:
                if fixed & s:
                    continue
                delta = sum((-1)**bin(s ^ t).count("1") * values[fixed | t]
                            for t in masks if t & s == t)
                assert delta == C[s]*selected(steps, s)
                counts["mixed differences"] += 1


def controls():
    # A primitive collision and its lift by a common complementary prime.
    # phi(3)+phi(5)=phi(7). These distinct masks violate the no-relation
    # hypothesis even though their active sets satisfy the threshold tests.
    keys, active, corners, coeff = cube(105, 11, ((11, 13), (9397, 9403)), True)
    for s in (3, 2):
        weights = {(s, 35): 1, (s, 21): 1, (s, 15): -1}
        mode = [0] + [weights.get(key, 0) for key in keys]
        assert sum(map(abs, mode)) == 3
        assert all(dot(coeff[r], mode) == 0 for r in active)
        assert all(dot(row, mode) == 0 for row in corners)
    # Without the gap, a cofactor deletion can change activity, and the
    # index and totient cutoffs can give different answers.
    assert 347 < 2**10 < 5*347
    assert phi(6*59) < 2**8 <= 6*59


def check():
    assert M == 23 and G == 3684 and G % 12 == 0
    levels, = check_partner(X, K, I, [J], 2*a(I)+a(I+1))
    assert (a(I-1-K)-a(J-1-K)) % 2 == 1
    counts = Counter()
    for case in CASES:
        verify_modes(*case, counts)
    assert all(counts[f"degree {d}"] for d in (1, 2, 3))
    assert counts["mixed maximal degrees"] and counts["constant cancellations"] == 3*len(CASES)
    controls()
    print("strict return", levels, "two mask collisions verified")
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
