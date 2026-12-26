"""Exact finite arithmetic checks for paired-reciprocal-square.md.

Run .venv/bin/python3 -B experiments/paired_reciprocal_square.py with python-flint.
The small block, slopes, row, gap and spline length are test parameters. This
does not test the asymptotic supply of gaps, the scan locations or a tail bound.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, gcd, isqrt, lcm, prod

from flint import fmpz


# (i, l, z) from the two-row minors at l = 7, 8, 10.
COLUMNS = ((108, 7, 6), (110, 7, -10), (96, 8, -4),
           (99, 8, 15), (80, 10, 4), (81, 10, -9))
D, PAST = 2, 3
BITS, ROW, G, T = 110, 2, 1_332_000, 2
AUX, Q = 1_331_023, 1_331_039
SMALL = (2, 3, 5, 7, 11)
PI = prod(SMALL)
H = 2 * PI * AUX   # 3 times the step 4 p_* product_{5 <= p <= 11} p
OFFSETS = range(-PAST, D + 1)
PRODUCTS = {i * (l + j) for i, l, _ in COLUMNS for j in OFFSETS}
M = 2 * PI * lcm(*PRODUCTS)
STAR = 729  # 81 * (10 - 1), in the past, not in the current row
WEIGHTS = tuple((-1)**b * sum((-1)**v * comb(4, v) * max(b - v*T, 0)**3
                               for v in range(5)) for b in range(4*T + 1))


def v2(x):
    assert x
    return (x & -x).bit_length() - 1


@lru_cache(None)
def phi(x):
    return int(fmpz(x).euler_phi())


def centered(x):
    return (x + (1 << (BITS - 1))) % (1 << BITS) - (1 << (BITS - 1))


def cofactor(v, n):
    return M // v * n + 1


@lru_cache(None)
def values(x):
    """Totient and V from the factorization, summing admissible divisors."""
    assert x > 2
    factors = [(int(p), e) for p, e in fmpz(x).factor()]
    assert prod(p**e for p, e in factors) == x
    assert all(fmpz(p).is_prime() for p, _ in factors)
    totient = smooth = x
    divisors = [(1, 1)]
    for p, e in factors:
        totient -= totient // p
        # (x/d, Pi)=1 requires the entire prime power in d at small p.
        if p <= BITS // 10:
            smooth -= smooth // p
            options = [(p**e, (p - 1)*p**(e - 1))]
        else:
            options = [(1, 1)] + [(p**k, (p - 1)*p**(k - 1))
                                    for k in range(1, e + 1)]
        divisors = [(d*t, f*g) for d, f in divisors for t, g in options]
    actual = 0
    for d, f in divisors:
        if 1 < d < x:
            assert x % d == 0 and gcd(x // d, PI) == 1
            actual += f
    assert actual + totient == smooth - int(gcd(x, PI) == 1)
    return totient, actual


def coefficients():
    for v in PRODUCTS:
        assert M % (2 * PI * v) == 0
    rows = {}
    for j in OFFSETS:
        row = Counter()
        for i, l, z in COLUMNS:
            k = l + j
            assert k >= 3 and phi(k) % 2 == 0
            row[i*k] += z * (phi(k) // 2)
        if j > 0:
            assert not any(row.values())
        rows[j] = row
    c = {v: sum(rows[-k][v] << k for k in range(PAST + 1)) for v in PRODUCTS}
    # The small prime 7 detects the binary moment at i = 81.
    assert all(i % 7 and 7 <= l < 14 and l + D < 14 for i, l, _ in COLUMNS)
    assert c[81*7] == (phi(7)//2) * sum(z << (l-7) for i, l, z in COLUMNS if i == 81)
    assert c[81*7] == -216
    a = min(v2(x) for x in c.values() if x)
    assert a == 1 and a < PAST and D + PAST + 2 < BITS
    assert not rows[0][STAR] and c[STAR] == -54 and v2(c[STAR]) == a
    return rows, c, a


def corners(reference):
    remote = (2 * ROW - reference) * H
    return tuple((x*G + y*H + z*remote, (-1)**(3-x-y-z))
                 for x, y, z in product((0, 1), repeat=3))


def square_starts():
    """Search the actual progression and exclude squares on the entire shift set."""
    slope = M // STAR
    result = []
    for k in range(1, 101):
        prime = 4*slope*k - 1
        if not fmpz(prime).is_prime():
            continue
        n, rem = divmod(prime**2 - 1, slope)
        assert not rem and n > 4*T*Q and prime % (4*slope) == 4*slope - 1
        assert cofactor(STAR, n) == prime**2
        assert phi(prime**2) == prime * (prime - 1) and v2(phi(prime**2)) == 1
        for reference in (0, 1):
            cube = corners(reference)
            assert len({b for b, _ in cube}) == 8
            assert all(b % Q for b, _ in cube if b)
            squares = []
            for offset in range(-4*T, 4*T+1):
                for b, _ in cube:
                    shift = b + Q*offset
                    assert (shift == 0) == (offset == 0 and b == 0)
                    for v in PRODUCTS:
                        x = cofactor(v, n + shift)
                        assert x > 2 and x % 4 == 1
                        assert v*x - STAR*prime**2 == v - STAR + M*shift
                        if isqrt(x)**2 == x:
                            squares.append((v, b, offset))
            assert squares == [(STAR, 0, 0)]
        result.append((n, prime))
        if len(result) == 2:
            return result
    raise AssertionError("too few primes in the test range")


@lru_cache(None)
def row(n, j):
    """Half-totient and proper-divisor combinations at one parameter."""
    half = actual = 0
    for i, l, z in COLUMNS:
        x = (M // i)*n + l + j
        totient, proper = values(x)
        assert totient % 2 == 0
        half += z * (totient // 2)
        actual += z * proper
        if j in OFFSETS:
            k = l + j
            u = cofactor(i*k, n)
            assert x == k*u and gcd(k, u) == 1
    if 1 <= j <= D:
        assert (half, actual) == (0, 0)
    return half, actual


def check_labels(n, reference, offset, rows, c, a, counts, full):
    """Check Z modulo the exact precision needed for (1), using V endpoints."""
    cube = corners(reference)
    x = n + Q*offset
    # The first square is also checked at all 110 bits in both references.
    length = BITS if full else D + PAST + 2
    delta = {}
    for j in range(1 - length, D + 1):
        half = actual = 0
        for b, sign in cube:
            u, v = row(x + b, j)
            half += sign * u
            actual += sign * v
            if j in OFFSETS:
                expected = sum(z * phi(cofactor(key, x + b))
                               for key, z in rows[j].items() if z)
                assert u == expected
        # Delta_h and Delta_R annihilate the affine part of V + phi.
        assert actual == -2 * half
        delta[j] = half, actual

    past = sum(delta[-k][0] << k for k in range(PAST + 1))
    expansion = 0
    for b, sign in cube:
        for v, coefficient in c.items():
            value = phi(cofactor(v, x + b))
            if offset or b or v != STAR:
                assert value % 4 == 0
            expansion += sign * coefficient * value
    assert past == expansion
    peak = int(offset == 0)
    assert past % (4 << a) == peak * (2 << a)
    if peak:
        assert v2(past) == a + 1

    labels = []
    for j in range(D + 1):
        # Summing the s_i^3 centered labels modulo 2^m telescopes exactly
        # to these eight proper-divisor endpoints. Truncating at 'length'
        # retains the exact residue modulo 2^length, even after centering.
        z = sum(delta[j - k][1] << k for k in range(length)) % (1 << length)
        f = sum(delta[j - k][0] << k for k in range(length))
        assert (z + 2*f) % (1 << length) == 0
        assert (z + (past << (j + 1))) % (1 << (j + PAST + 2)) == 0
        assert z % (8 << (a + j)) == peak * (4 << (a + j))
        if peak:
            assert v2(z) == a + j + 2
        labels.append(z)
        counts["endpoint labels"] += 1
        counts["full precision"] += int(length == BITS)
    return past, labels


def check_small_box(n, reference):
    """Directly sum centered R labels on a small box, independently of A."""
    remote = (2*ROW - reference)*H
    t0 = (M // 81)*n + 10 - BITS - reference*H

    @lru_cache(None)
    def window(t):
        return sum(values(t + k)[1] << (BITS - k) for k in range(1, BITS + 1))

    def difference(t, l):
        v = t + l*H
        return window(v + H + G) - window(v + H) - window(v + G) + window(v)

    total = 0
    for alpha, beta, gamma in product(range(2), repeat=3):
        t = t0 + alpha*G + beta*H + gamma*remote
        total += centered(difference(t, 2*ROW) - difference(t, reference))
    endpoints = sum(sign * window(t0 + reference*H + 2*b)
                    for b, sign in corners(reference))
    assert centered(total) == centered(endpoints)


def check():
    assert tuple(p for p in range(2, BITS//10 + 1) if fmpz(p).is_prime()) == SMALL
    assert G > BITS**3 and G % 12 == 0
    assert all(BITS**3 <= p <= 2*BITS**3 and fmpz(p).is_prime() for p in (AUX, Q))
    assert all((G+j) % AUX for j in range(-3*BITS, 3*BITS + 1))
    assert [i for i, w in enumerate(WEIGHTS) if w % 2] == list(range(1, 4*T, 2))
    assert all(sum(i**k * w for i, w in enumerate(WEIGHTS)) == 0 for k in range(4))
    rows, c, a = coefficients()
    starts = square_starts()
    counts = Counter()
    zero_rows = set()
    for reference in (0, 1):
        check_small_box(starts[0][0], reference)
        amplified = set()
        for n, prime in starts:
            shifted = {t: check_labels(n, reference, t, rows, c, a, counts,
                                       full=(n == starts[0][0] and t == 0))
                       for t in range(-4*T, 4*T + 1)}
            zero_rows.update((n + Q*t + b, j) for t in shifted for b, _ in corners(reference)
                             for j in range(1, D + 1))
            for s in range(4*T + 1):
                odd = s % 2
                spline_past = sum(w * shifted[u-s][0] for u, w in enumerate(WEIGHTS))
                assert spline_past % (4 << a) == odd * (2 << a)
                if odd:
                    assert n - Q*s not in amplified
                    amplified.add(n - Q*s)
                for j in range(D + 1):
                    spline = sum(w * shifted[u-s][1][j] for u, w in enumerate(WEIGHTS))
                    assert spline % (8 << (a+j)) == odd * (4 << (a+j))
                    if odd:
                        assert v2(spline) == a + 2 + j
                        counts["spline hits"] += 1
                    else:
                        counts["spline controls"] += 1
        assert len(amplified) == 2*T*len(starts)
        print("reference", reference, "distinct amplified starts", len(amplified))
    print("M d a q T", M, D, a, Q, T)
    print("products", len(PRODUCTS), "nonzero past coefficients", sum(bool(x) for x in c.values()))
    print("square starts (n, prime)", starts)
    assert all(row(n, j) == (0, 0) for n, j in zero_rows)
    print("exact zero rows", len(zero_rows))
    print("proper-divisor evaluations", values.cache_info().misses)
    print(dict(sorted(counts.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
