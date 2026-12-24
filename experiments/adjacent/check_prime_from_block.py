"""Check a finite instance of the rounding comparison by trial division."""
from fractions import Fraction
from functools import lru_cache
from math import isqrt


@lru_cache(None)
def phi(n):
    value = n
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            value = value//p*(p-1)
            while n % p == 0:
                n //= p
    return value//n*(n-1) if n > 1 else value


def level(n):
    word = sum((phi(n-i)//2) << (i-1) for i in range(1, 17))
    return (word & -word).bit_length()


def check():
    n, d, A, M, K = 1434062, 14, 14, 1, 524294
    b = 13
    u, v = n-K-1, n+d-K-1
    assert K+4 <= u < v <= 2*K+2
    assert u % 4 == 3 and phi(u) == u-1 and phi(v) % 4 == 0
    assert phi(n) == phi(n+d)
    assert (level(n), level(n+d)) == (2, 4)
    f = n+d+A+1
    p = 31
    assert f == p*46261 and phi(46261) == 46260
    assert all(h % p for h in range(n, f))

    def diff(i):
        return (phi(n+i)-phi(n+d+i))//2

    block = sum(Fraction(diff(i), 2**(i+M+1)) for i in range(A+1))
    observed = (-block) % 1
    assert observed == Fraction(2115, 8192)
    assert (observed * 2**b).denominator == 1
    # Use only the bin's left endpoint and a unit Euler factor in the rule.
    Z = (n+d)//16*16
    C = Fraction((Z+A+1)*(2**d-1), 2**(A+M+d+3))
    assert 21 < C/observed < Fraction(43, 2)

    # Estimate R=(s_{n+A}-s_{n+d+A})/2^(A+M+1) independently.
    terms = 64
    R = sum(Fraction(diff(i+A), 2**(i+A+M+1)) for i in range(1, terms+1))
    error = Fraction(n+d+A+terms+2, 2**(terms+A+M+2))
    low, high = R-error-Fraction(1, 2**b), R+error
    assert 0 < low <= high < 1
    assert p-Fraction(1, 4) < C/high <= C/low < p+Fraction(1, 4)
    print('center totient', phi(n))
    print('current totients', phi(u), phi(v))
    print('observed', observed, 'ratio', float(C/observed))
    print('required interval', float(C/high), float(C/low))
    print('power of two covered', n-M-2)


if __name__ == '__main__':
    check()
