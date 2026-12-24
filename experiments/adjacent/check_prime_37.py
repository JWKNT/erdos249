"""Verify a one-bit split and two disjoint tail intervals by trial division."""
from fractions import Fraction as F
from math import gcd

from check_prime_from_block import phi


X, K, D, h, p = 19526906, 19527828, 23, 2, 37
B = 2**(D+1+h)
pairs = ((51509600, 49434380), (49317128, 52722644))


def a(n):
    return phi(n)//2


def prefix(n, bits):
    return sum(a(n-i) << i for i in range(bits)) % 2**bits


def later(n, v, count):
    center = sum(F(a(n+D+i)-a(v+D+i), 2**i) for i in range(1, count+1))
    radius = F(max(n, v)+D+count+2, 2**(count+1))
    return center, radius


def check_pair(n, v):
    u, w = n-1-K, v-1-K
    assert K+4 <= min(u, w) < max(u, w) <= 2*K+2
    assert phi(u) == u-1 and u % 4 == 3 and a(w) % 2 == 0
    assert (n-v) % 8 == 4 and phi(n) == phi(v)
    for i, pos in ((n, 1), (v, 2)):
        assert 24*X <= 10*i <= 27*X
        assert phi(i-1) == i-2 and prefix(i-2, h) == 0
        assert [k for k in range(D+3) if (i+k) % p == 0] == [D+pos]
    assert (prefix(n-1, h), prefix(v-1, h)) == (3, 1)
    assert (prefix(n, h+1)-prefix(v, h+1)) % 8 == 4
    block = sum(F(a(n+i)-a(v+i), 2**(i+1+h)) for i in range(D+1))
    assert -block % 1 == F(8029159, 8388608)
    lift = (prefix(n+D, 27)-prefix(v+D, 27)) % (2*B)
    assert lift % B == B-30678840
    assert max(n, v)+D+2 < 2*30678840 < B
    print('pair', n, v, 'totient', phi(n), 'positions', u, w, 'lift', lift)
    return lift


def check():
    assert X <= K <= 103*X//100 and phi(p) == p-1 and p > D+2
    assert len({n for pair in pairs for n in pair}) == 4
    assert gcd(*(abs(n-v) for n, v in pairs)) == 12
    assert [check_pair(*pair) for pair in pairs] == [103538888, 36430024]
    for count, bounds in ((6, ((-68775, 736064), (-1512699, -688906))),
                          (7, ((135180, 537600), (-1323496, -911599)))):
        for pair, (lo, hi) in zip(pairs, bounds):
            value, err = later(*pair, count)
            assert lo < value-err < value+err < hi
            print(count, 'terms', value, '+/-', err)
        assert bounds[1][1] < bounds[0][0]

    # The difference of the two later sums divided by B.
    (s, e), (t, f) = (later(*pair, 128) for pair in pairs)
    value, err = (s-t)/B, (e+f)/B
    left = F(361182565739925055, 16592235694623854957)
    right = F(128157102633377138, 5887362941998281783)
    mid = F(left.numerator+right.numerator, left.denominator+right.denominator)
    assert left < value-err < mid < value+err < right
    assert mid.denominator % 2 == 0
    for a0, a1 in ((left, mid), (mid, right)):
        assert a1.numerator*a0.denominator-a0.numerator*a1.denominator == 1
    bound = mid.denominator+min(left.denominator, right.denominator)
    assert bound == 28366961578620418523 and bound % 2
    witness = F(mid.numerator+right.numerator, bound)
    assert witness.denominator == bound and abs(value-witness) < err
    print('normalized difference', value, '+/-', err)
    print('least odd denominator in interval', bound)


if __name__ == '__main__':
    check()
