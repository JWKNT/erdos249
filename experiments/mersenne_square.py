"""Check the rational squares and fixed-gap tests in mersenne-square.md.

Use python3 -B experiments/mersenne_square.py from the repository root.
All observations have rigorous integer enclosures. For the smaller
squares an independent rational computation checks the enclosures.
"""
from fractions import Fraction
from math import factorial
from mobius_square import mobius, denominator


def totients(y):
    phi = list(range(y+1))
    for p in range(2, y+1):
        if phi[p] == p:
            for i in range(p, y+1, p):
                phi[i] -= phi[i]//p
    return phi


def expansion(y, mu):
    phi = totients(y)
    weights = [0]*(1+y*y)
    for a in range(1, y+1):
        for d in range(1, y+1):
            weights[a*d] += phi[a]*mu[d]
    return [(m, v) for m, v in enumerate(weights) if v]


def enclose(terms, bits):
    # Enclose each signed summand by consecutive multiples of 2^-bits.
    parts = [0]*(bits+1)
    low = 0
    for m, v in terms:
        for pos in range(m, bits+1, m):
            parts[pos] += v
        low += (v << (bits % m))//((1 << m)-1)
    whole = 0
    for start in range(1, bits+1, 256):
        chunk = parts[start:start+256]
        value = 0
        for digit in chunk:
            value = 2*value+digit
        whole = (whole << len(chunk))+value
    return whole+low, whole+low+len(terms)


def convergents(y, lo, hi, unit):
    left, right = 1 << (y*y//2-2*y-1), 1 << (y*y//2+2*y+1)
    assert y % 2 == 0
    p, q, s, t = lo, unit, hi, unit
    prev, den, count = 1, 0, 0
    while den <= right:
        assert q and t
        a, b = divmod(p, q)
        c, d = divmod(s, t)
        assert a == c
        if left <= den <= right:
            count += 1
        prev, den = den, a*den+prev
        p, q, s, t = q, b, t, d
    return count


def distance(lo, hi, unit, factor):
    m = lo*factor % unit
    lower = min(m, unit-m)-(hi-lo)*factor
    assert lower > 0
    return 10**6*lower//unit


def check(y, mu, cyclotomic):
    terms = expansion(y, mu)
    bits = 2*y*y+1024
    unit = 1 << bits
    lo, hi = enclose(terms, bits)
    if y <= 32:
        direct = sum(Fraction(v, (1 << m)-1) for m, v in terms)
        assert lo < direct*unit < hi
    hits = convergents(y, lo, hi, unit)
    assert hits
    M = factorial(y)*denominator(y, mu)
    short = [(m, v) for m, v in terms if m > y]
    enlarged = M
    for j in range(1, y+1):
        if not mu[j]:
            enlarged *= cyclotomic[j]
    assert all(enlarged % ((1 << j)-1) == 0 for j in range(1, y+1))
    low, high = enclose(short, bits)
    # The omitted terms disappear after multiplication by enlarged.
    omitted = sum(v*(enlarged//((1 << m)-1)) for m, v in terms if m <= y)
    assert (lo-low)*enlarged <= omitted*unit <= (hi-high)*enlarged
    d1 = distance(lo, hi, unit, (3*M) << (y*y//2-1))
    d2 = distance(low, high, unit, (3*enlarged) << (2*y*y//5-1))
    assert (min(d1, d2) << (10*y)) > 10**6
    print(y, len(short), hits, d1, d2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    sizes = (16, 24, 32, 48, 64, 80, 96, 128, 160, 192, 256)
    mu, _ = mobius(max(sizes))
    cyclotomic = {}
    for j in range(1, max(sizes)+1):
        n = (1 << j)-1
        for k, divisor in cyclotomic.items():
            if not j % k:
                n, rem = divmod(n, divisor)
                assert rem == 0
        cyclotomic[j] = n
    print("Y composite_moduli hits gap2_floor_millionths gap2_composite_floor_millionths")
    for y in sizes:
        check(y, mu, cyclotomic)
