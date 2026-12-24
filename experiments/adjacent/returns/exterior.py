"""Integer checks of chen-exterior.md with z=3.

Run python3 -B experiments/adjacent/returns/exterior.py from the repo root.
The separate geometry check evaluates the two physical positions.
"""
from functools import lru_cache
from math import factorial, gcd, isqrt, prod


def primes_through(limit):
    sieve = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    return [i for i in range(2, limit+1) if sieve[i]]


def power_above(n, p):
    v = 1
    while v < n:
        v *= p
    return v


def parameters(n):
    Q = factorial(isqrt(n.bit_length()-1))
    Q //= Q & -Q
    V = (1 << (n//16))*prod(power_above(2*n, p) for p in (2, 3))
    N = V*n
    lam = V
    for p in (2, 3):
        if n % p:
            lam = (lam//p)*(p-1)
    r = (32*Q*N-1).bit_length()
    H = (n**4-1).bit_length()
    return Q, N, lam, r, r+H


LIMIT = 128
MAX_ARGUMENT = 10*parameters(LIMIT)[1]
primes = primes_through(isqrt(MAX_ARGUMENT)+1)


@lru_cache(None)
def half(m):
    assert 3 <= m < MAX_ARGUMENT
    rem, value = m, m
    for p in primes:
        if p*p > rem:
            break
        if rem % p == 0:
            value -= value//p
            while rem % p == 0:
                rem //= p
    if rem > 1:
        value -= value//rem
    assert value % 2 == 0
    return value//2


def exterior(n, queries):
    Q, N, lam, r, D = parameters(n)
    unit = 1 << D
    assert max(r, D-1-r) < n
    assert Q*(9*N+D+1)*n**4 <= unit
    raw = 0
    for i in range(D):
        t = i-r
        if t == 0:
            continue
        for c, sign in ((9, 1), (8, -1)):
            index = c*N+t
            u, v, phi_u = 1, index, 1
            for p in (2, 3):
                if v % p == 0:
                    phi_u *= p-1
                    u *= p
                    v //= p
                    while v % p == 0:
                        phi_u *= p
                        u *= p
                        v //= p
            assert t % u == 0 and u*v == index and gcd(v, 6) == 1
            assert index % n and v % n and v > n
            queries.add(v)
            raw += (Q*sign*phi_u*half(v)) << (D-1-i)
    step = Q*lam << (D-1-r)
    assert 128*n*n*step > unit >= 64*n*step and n**3*step > 2*unit
    residue = (raw+unit//2) % unit - unit//2
    best = min(abs(residue+step*b+shift) for b in range(1, n//2+1)
               for shift in (-unit, 0, unit))
    return residue, best, unit


def geometry(n):
    Q, N, _, r, _ = parameters(n)
    for u in range((54*N+9)//10, 55*N//10+1):
        if u % 4 == 3 and 2*half(u) == u-1 and half(u-N) % 2 == 0:
            k = 9*N-r-1-u
            assert k+3 <= u-N < u <= 2*k+2
            assert u-N+k+1 == 8*N-r
            assert Q*(half(u)-half(u-N)) % 2
            return u, u-N, k
    raise AssertionError("No odd pairing")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    queries, positive, margins = set(), [], []
    for n in range(64, LIMIT+1):
        residue, best, unit = exterior(n, queries)
        assert best*n**3 > unit
        margins.append((best*n**3//unit, n))
        if residue >= 0:
            positive.append(n)
        if n in (64, 80, 96, 112, 128):
            print("n", n, "parameters", parameters(n),
                  "centered E in millionths (floor)", 10**6*residue//unit)
    print("nonnegative", len(positive), positive)
    print("smallest floor ratio to tolerance and index", min(margins))
    print("distinct queries", len(queries), "range", min(queries), max(queries))
    for n in (64, 80, 96, 112, 128):
        print("geometry", n, geometry(n))
