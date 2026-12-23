"""Exact finite certificates for the individual windows in prime-power-units.md."""
from fractions import Fraction
from math import gcd, lcm


def phi(n):
    result, r = n, 2
    while r*r <= n:
        if not n % r:
            result -= result//r
            while not n % r:
                n //= r
        r += 1
    if n > 1:
        result -= result//n
    return result


def certify(m, b):
    F = 2**m
    assert b > m+2 and phi(b) == b-1
    assert (b-1) % (2*F) == F
    H = F
    for c in (1, 2):
        for i in range(1, m+1):
            divisor = c*b-i
            assert gcd(b, divisor) == 1
            # Contribution to A_m(c*b**j - 1) is 2**(i-1) * phi(...)/2.
            assert (phi(divisor) << (i-1)) % (2*F) == 0
            H = lcm(H, phi(divisor))
    assert pow(b, H, 2*F) == 1
    for c in (1, 2):
        assert all(pow(b, H, c*b-i) == 1 for i in range(1, m+1))

    T = Fraction(b-1, 2*b)
    J = 26
    margins = []
    for c in (1, 2):
        def term(i):
            n = c*b+i
            return Fraction(phi(n), n << i)
        U = sum(term(i) for i in range(1, J+1))
        W = term(c)
        margins.extend((T-(U-W+Fraction(1, 1 << J)), U-T))
    assert min(margins) > Fraction(1, 50)
    return H, min(margins)


if __name__ == '__main__':
    print('m\tbase\tH\tmargin_lower_bound')
    for m, b in enumerate((31, 157, 1753, 14737, 24097, 1580737), start=1):
        H, margin = certify(m, b)
        print(m, b, H, f'{(margin*10**6)//1}/1000000', sep='\t')
