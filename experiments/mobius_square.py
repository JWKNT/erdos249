"""Rigorous interval and continued fraction checks for mobius-square.md.

Run python3 -B experiments/mobius_square.py from the repository root.
No decimal or floating point arithmetic is used.
"""
from fractions import Fraction
from math import factorial


def mobius(n):
    mu = [1]*(n+1)
    primes = []
    seen = bytearray(n+1)
    for p in range(2, n+1):
        if seen[p]:
            continue
        primes.append(p)
        for m in range(p, n+1, p):
            mu[m] *= -1
            seen[m] = 1
        for m in range(p*p, n+1, p*p):
            mu[m] = 0
    return mu, primes


def denominator(y, mu):
    D = 1
    cyclotomic = {}
    for d in range(1, y+1):
        if not mu[d]:
            continue
        value = (1 << d)-1
        for a, f in cyclotomic.items():
            if d % a == 0:
                value, remainder = divmod(value, f)
                assert remainder == 0
        cyclotomic[d] = value
        D *= value**2
        assert D % ((1 << d)-1)**2 == 0
    return D


def eisenstein_square(y, n, mu, sigma):
    # Collect equal dilations, then compute the integer numerator over 2^n.
    weights = [0]*(y*y+1)
    for d in range(1, y+1):
        for e in range(1, y+1):
            weights[d*e] += mu[d]*mu[e]
    coefficients = [0]*(n+1)
    for k, count in enumerate(weights):
        if count:
            for i in range(1, n//k+1):
                coefficients[i*k] += count*sigma[i]
    # Group consecutive chunks to avoid repeated shifts of a large integer.
    total = 0
    for a in range(1, n+1, 256):
        block = coefficients[a:a+256]
        acc = 0
        for value in block:
            acc = 2*acc+value
        total = (total << len(block))+acc
    # Each coefficient at m is bounded by y^2*m^2.
    return total, y*y*(n*n+4*n+6)


def next_quotients(lo, hi, unit, M, y):
    # Compare exact endpoint floors after every reciprocal step.
    x, u, z, v = lo, unit, hi, unit
    q_prev, q = 1, 0
    count, largest = 0, 0
    middle = y*y//2
    assert 2*middle == y*y
    hits = 0
    best = y*y
    while q <= max(M, 1 << (middle+2*y)):
        assert u and v
        a, rem = divmod(x, u)
        b, other = divmod(z, v)
        assert a == b, "Increase truncation length"
        if 0 < q <= M:
            largest = max(largest, a)
            count += 1
        if (1 << (middle-2*y)) <= q <= (1 << (middle+2*y)):
            hits += 1
            shift = q.bit_length()-1-middle
            if abs(shift) < abs(best):
                best = shift
        q_prev, q = q, a*q+q_prev
        x, u, z, v = u, rem, v, other
    assert hits > 0
    return count, largest, hits, best


def check(y, mu, sigma):
    n = 2*y*y+512
    unit = 1 << n
    D = denominator(y, mu)
    M = factorial(y)*D
    center, error = eisenstein_square(y, n, mu, sigma)
    count, largest, hits, best = next_quotients(center-error, center+error, unit, M, y)
    residue = center*M % unit
    lower = min(residue, unit-residue)-M*error
    assert lower > 0 and (lower << (3*y)) > unit
    assert largest.bit_length()*1000 <= 143*y*y
    print(y, D.bit_length(), M.bit_length(), count, largest,
          10**6*lower//unit, hits, best)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    mu, primes = mobius(2000)
    partial = Fraction(1)
    for p in primes:
        partial *= Fraction(p**3-2*p+1, p**3)
    assert partial < Fraction(4285, 10000)
    sizes = (32, 48, 64, 80, 96, 128, 160, 192, 256)
    N = 2*max(sizes)**2+512
    sigma = [0]*(N+1)
    for d in range(1, N+1):
        for i in range(d, N+1, d):
            sigma[i] += d
    print("Y bits(D) bits(M) convergents largest_next distance_floor_millionths hits floor_log_offset")
    for y in sizes:
        check(y, mu, sigma)
