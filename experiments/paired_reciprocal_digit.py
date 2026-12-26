"""Check paired-reciprocal-digit.md with a one-offset zero block.

Run python3 -B experiments/paired_reciprocal_digit.py. These small indices and
gap test the integer identities and the CRT argument, not the asymptotic
construction of the strict pair or the location of its translates.
"""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm, prod


COLUMNS = ((12, 7, 1), (8, 11, -1))  # i, l, z
G, P0, LENGTH = 12, 19, 190
SMALL = (2, 3, 5, 7, 11)
SELECTED = (17, 19)
TESTS = (13,) + SELECTED
PI = prod(SMALL + TESTS)
M = lcm(84, 88, 96) * prod(SMALL)
Q = prod(SELECTED)
PERIOD = prod(TESTS)
STAR = 84


def primes_through(bound):
    sieve = bytearray(b"\x01") * (bound + 1)
    for p in range(2, isqrt(bound) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((bound - p*p) // p + 1)
    return [p for p in range(2, bound + 1) if sieve[p]]


def valuation(x):
    assert x
    return (x & -x).bit_length() - 1


def crt(residues):
    value = 0
    for q, residue in zip(TESTS, residues):
        part = PERIOD // q
        value += residue * part * pow(part, -1, q)
    n = (value - 1) % PERIOD + 1
    assert tuple(n % q for q in TESTS) == residues
    return n


def check():
    assert tuple(primes_through(P0)) == SMALL + TESTS
    assert all(M % (i * (l + j) * prod(SMALL)) == 0
               for i, l, _ in COLUMNS for j in (0, 1))
    assert all(i * (l + 1) == 96 for i, l, _ in COLUMNS)

    # Compute the small weights by the defining coprime count.
    def coprime_count(x):
        return sum(gcd(t, x) == 1 for t in range(1, x + 1))

    assert coprime_count(8) == coprime_count(12) == 4
    b = {i*l: z * coprime_count(l) for i, l, z in COLUMNS}
    a = min(valuation(value) for value in b.values())
    E = tuple(v for v in b if (b[v] >> a) & 1)
    assert b == {84: 6, 88: -10} and a == 1 and E == (84, 88)
    assert gcd(M * G * prod(E), Q) == 1
    assert all((v - STAR) % Q for v in E if v != STAR)

    def admissible(w):
        return gcd(w, Q) == 1 and all(
            any((v + w*M*G) % q not in (0, STAR % q) for q in SELECTED)
            for v in E)

    w = next(w for w in range(1, Q + 1) if admissible(w))
    assert w == 1
    slopes = {i: w*M // i for i, _, _ in COLUMNS}
    bound = max(slopes[i]*(PERIOD + G) + l + 1 for i, l, _ in COLUMNS)
    primes = primes_through(isqrt(bound))

    def factor(x):
        assert 1 < x <= bound
        for p in primes:
            if p*p > x:
                break
            if x % p == 0:
                exponent = 0
                while x % p == 0:
                    x //= p
                    exponent += 1
                yield p, exponent
        if x > 1:
            yield x, 1

    def phi(x):
        return prod((p - 1) * p**(e - 1) for p, e in factor(x))

    def smooth_value(x):
        # Compute x F_{P0}(x) without any floating point division.
        value = x
        for p in SMALL + TESTS:
            if x % p == 0:
                value -= value // p
        return value

    @lru_cache(None)
    def values(x):
        """Compute phi(x) and V(x), enumerating every divisor with its totient."""
        divisors = [(1, 1)]
        totient = x
        for p, e in factor(x):
            totient -= totient // p
            powers = [(1, 1)] + [(p**j, (p - 1)*p**(j - 1))
                                  for j in range(1, e + 1)]
            divisors = [(d*t, f*g) for d, f in divisors for t, g in powers]
        assert divisors[-1] == (x, totient)
        assert sum(f for d, f in divisors) == x
        proper = 0
        for d, f in divisors:
            if 1 < d < x and gcd(x // d, PI) == 1:
                assert x % d == 0 and d * P0 < x
                proper += f
        assert proper + totient == smooth_value(x) - int(gcd(x, PI) == 1)
        return totient, proper

    def u(v, n):
        return w*M // v * n + 1

    @lru_cache(None)
    def row(n, j):
        left = values(slopes[12]*n + 7 + j)
        right = values(slopes[8]*n + 11 + j)
        result = tuple(x - y for x, y in zip(left, right))
        if j == 1:
            assert slopes[12]*n + 8 == 8*u(96, n)
            assert slopes[8]*n + 12 == 12*u(96, n)
            assert left == right and result == (0, 0)
        if j == 0:
            expected_phi = sum(b[v]*phi(u(v, n)) for v in E)
            expected_total = sum(b[v]*smooth_value(u(v, n)) for v in E)
            assert result == (expected_phi, expected_total - expected_phi)
            assert result[0] % 4 == result[1] % 2 == 0
        if j == -1:
            assert all(value % 2 == 0 for value in left + right)
        return result

    def difference(n, j):
        return tuple(x - y for x, y in zip(row(n + G, j), row(n, j)))

    def terms(n):
        return tuple(int(all(u(v, n + shift) % q for q in TESTS))
                     for shift in (0, G) for v in E)

    # Use every CRT tuple. Check (3) against the divisor sums at both starts.
    hits = set()
    seen = set()
    for residues in product(*(range(q) for q in TESTS)):
        n = crt(residues)
        assert n not in seen
        seen.add(n)
        assert difference(n, 1) == (0, 0)
        prev_phi, prev_v = difference(n, -1)
        cur_phi, cur_v = difference(n, 0)
        bit = sum(terms(n)) % 2
        assert cur_phi % 4 == 0 and cur_v % 4 == 2*bit
        # Any older summands in the labels vanish at the precision tested.
        for j in (0, 1):
            mod = 1 << (j + 2)
            assert ((cur_phi + 2*prev_phi) << j) % mod == 0
            assert ((cur_v + 2*prev_v) << j) % mod == bit * (2 << j)
        if bit:
            assert valuation(cur_v) == a
            hits.add(n)
    assert len(seen) == PERIOD and len(hits) == 1790

    # Check the isolation of (STAR, sigma=0) term by term in every CRT square.
    choices = [(0, -STAR * pow(w*M, -1, q) % q) for q in SELECTED]
    assert all(x != y for x, y in choices)
    admitted = 0
    witnesses = []
    for r in range(13):
        square = [crt((r,) + pair) for pair in product(*choices)]
        parity = tuple(sum(column) % 2 for column in zip(*(terms(n) for n in square)))
        allowed = int(u(STAR, r) % 13 != 0)
        assert parity == (allowed, 0, 0, 0)
        assert sum(n in hits for n in square) % 2 == allowed
        if allowed:
            admitted += 1
            witnesses.append(next(n for n in square if n in hits))
    assert admitted == 12 and len(set(witnesses)) == admitted

    # Evaluate both full 190-term labels on the CRT witnesses and a non-hit.
    mask = (1 << LENGTH) - 1
    samples = witnesses + [min(seen - hits)]
    for n in samples:
        for j in (0, 1):
            label_phi = label_v = 0
            for h in range(LENGTH):
                f_phi, f_v = difference(n, j - h)
                label_phi += f_phi << h
                label_v += f_v << h
            assert (label_phi & mask) % (4 << j) == 0
            assert (label_v & mask) % (4 << j) == (2 << j) * (n in hits)
            if n in hits:
                assert valuation(label_v) == valuation(label_v & mask) == j + 1

    print("M G P0 Q w a", M, G, P0, Q, w, a)
    print("b", b, "slopes", slopes)
    print("CRT choices", choices, "admitted squares", admitted)
    print("period hits first-hit", PERIOD, len(hits), min(hits))
    print("full label starts", len(samples), "divisor sums", values.cache_info().misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
