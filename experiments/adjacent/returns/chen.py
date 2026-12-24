"""Check seven two-position returns using trial division and integer arithmetic."""
from functools import lru_cache
from math import gcd
from fractions import Fraction


@lru_cache(None)
def phi(n):
    assert n >= 1
    result, d = n, 2
    while d*d <= n:
        if n % d == 0:
            result -= result // d
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        result -= result // n
    return result


def prime(n):
    return n > 1 and phi(n) == n-1


def a(n):
    return phi(n) // 2


def block(c, d, ell, q, p):
    assert c % 2 == 1 and d % 4 == 2 and gcd(c, d) == 1
    assert phi(c) == phi(d)
    assert prime(p) and prime(q) and (ell == 1 or prime(ell))
    assert ell < q and gcd(ell*q, d) == gcd(p, c) == 1
    n = c*p
    assert n+1 == d*ell*q
    T = 2*p + phi(ell)*(q-1)
    H = 2*d*ell + c*phi(ell)
    assert H*q == c*T + c*phi(ell) + 2
    assert H*p == d*ell*T + phi(ell)*(d*ell-1)
    assert phi(c)*(T-2) == 2*(2*a(n)+a(n+1))
    return n, T, phi(c)


def tail_interval(i, bits=60):
    # The omitted sum is between 0 and (i+bits+2) / 2^(bits+1).
    numer = sum(a(i+j) << (bits-j) for j in range(1, bits+1))
    lo = Fraction(numer, 1 << bits)
    return lo, lo + Fraction(i+bits+2, 2 << bits)


def check(left, right, K, expected):
    n, T, F = block(*left)
    v, other, G = block(*right)
    assert n > v and T == other and F == G
    u, w = n-1-K, v-1-K
    assert K+5 <= w < u <= 2*K+2 and (a(u)-a(w)) % 2 == 1
    d = a(n)-a(v)
    assert d != 0 and a(n+1)-a(v+1) == -2*d
    r = max(expected)
    assert r < K
    # The last r terms give P_{n-1} - P_{v-1} modulo 2^r.
    p = sum((a(n-j)-a(v-j)) << (j-1) for j in range(1, r+1))
    values = [p, 2*p+d, 4*p]
    assert [(x & -x).bit_length() for x in values] == expected
    assert expected[1] < expected[0] and expected[2] == expected[0]+2
    lo, hi = tail_interval(n+1)
    vlo, vhi = tail_interval(v+1)
    assert lo-vhi > 0 or hi-vlo < 0
    print(f"n={n} v={v} K={K} positions=({u},{w}) "
          f"d={d} levels={expected} W={F*(T-2)//2}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required. Run without -O.")
    # Each block is (c, d, ell, q, p).
    t = 53
    n, v, q = 36*t-7, 34*t-1, 6*t-1
    assert 7*q-3 == 42*t-10 == 2216
    assert (a(n), a(v), a(n+1), a(v+1)) == (950, 900, 316, 416)
    assert (a(n-1-726), a(v-1-726)) == (293, 178)
    lo, hi = tail_interval(n+1, 4)
    vlo, vhi = tail_interval(v+1, 4)
    assert lo-vhi == 61 and hi-vlo == Fraction(1417, 8)
    check((1, 2, 3, q, n), (1, 2, 17, t, v), 726, [3, 2, 5])

    check((35, 78, 29, 65003, 4201051), (35, 78, 797, 2351, 4175779),
          58460921, [9, 6, 11])
    check((35, 78, 23, 339959, 17425327), (35, 78, 1, 7756757, 17286487),
          242010821, [7, 6, 9])
    check((35, 78, 31, 360197, 24884467), (35, 78, 1, 11100097, 24737359),
          346323041, [6, 5, 8])
    check((39, 70, 1, 5562097, 9983251), (35, 78, 409, 11443, 10430131),
          146021837, [12, 8, 14])
    check((39, 70, 23, 649577, 26815871), (35, 78, 101, 123457, 27788407),
          389037701, [10, 6, 12])
    check((111, 182, 41, 295411, 19859071), (111, 182, 1, 12042809, 19745867),
          876716502, [8, 5, 10])
