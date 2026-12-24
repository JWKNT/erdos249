"""Verify the two equal-totient pairs and the odd-denominator bound."""
from fractions import Fraction as F
from math import gcd

from check_prime_from_block import level, phi


def check_pair(n, marker_offset):
    d, A, M, K, p = 10, 16, 1, 16777226, 107
    prime = n // 10
    other = (prime + 1) // 2
    assert n == 10 * prime and n + d == 20 * other
    assert phi(prime) == prime - 1 and phi(other) == other - 1
    assert phi(n) == phi(n + d) == 4 * (prime - 1)
    assert (level(n), level(n + d)) == (2, 4)
    u, v = n - 1 - K, n + d - 1 - K
    assert K + 4 <= u < v <= 2 * K + 2
    assert u % 4 == 3 and phi(u) == u - 1 and phi(v) % 4 == 0
    assert phi(p) == p - 1
    assert [i for i in range(-d-A, 3) if (n+d+A+i) % p == 0] == [marker_offset]

    def diff(i):
        return (phi(n + i) - phi(n + d + i)) // 2

    V = sum(F(diff(i), 2**(i+1+M)) for i in range(A+1))
    assert -V % 1 == F(96427, 131072)
    terms = 64
    R = sum(F(diff(i+A), 2**(i+A+1+M)) for i in range(1, terms+1))
    err = F(n+d+A+terms+2, 2**(terms+A+M+2))
    assert V + R == sum(F(diff(i), 2**(i+1+M)) for i in range(A+terms+1))
    print(n, 'prime factors', prime, other, 'level pair', level(n), level(n+d),
          'earlier fraction', -V % 1, 'later fraction', float(R % 1))
    return R, err


def check():
    n, w = 36267730, 48384730
    assert (w-n) % 420 == 0 and w-n == 12117000
    r, a = check_pair(n, 1)
    s, b = check_pair(w, 2)
    center, err = (s-r) % 1, a+b
    assert F(211874532798414, 10**15) < center-err < center+err < F(211874532798415, 10**15)
    # Farey neighbors enclose the interval. Its only small-denominator
    # point between the two outer endpoints has even denominator.
    mid = F(20863131, 98469272)
    left = F(121653130, 574175331)
    right = F(3525656 + 6*mid.numerator, 16640301 + 6*mid.denominator)
    assert left < center-err < mid < center+err < right
    assert mid.denominator % 2 == 0
    bound = mid.denominator + min(left.denominator, right.denominator)
    assert bound == 672644603
    for f, g in ((left, mid), (mid, right)):
        assert g.numerator*f.denominator - f.numerator*g.denominator == 1
    # The lower bound is sharp for odd denominators in this interval.
    num = left.numerator + mid.numerator
    assert gcd(num, bound) == 1 and bound % 2
    assert abs(F(num, bound)-center) < err
    print('difference modulo one', center, 'error at most', err)
    print('neighbors', left, mid, right, 'least odd denominator', bound)


if __name__ == '__main__':
    check()
