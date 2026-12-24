"""Finite checks of the two half-integer tests in chen-bracket.md.

Run with python3 bracket.py. The width U/8 here is just a numerical
parameter, not a claim about the asymptotic supply interval.
"""
from fractions import Fraction

from partners import a

X, K = 1 << 22, 4194325
n, v = 10908057, 10574877
t, U = 168884, 168888
J, J_U = 147384, -141160
BITS = 64
MOD = 1 << BITS


def prefix(s):
    """Low bits of P(s) from the final BITS increments alone."""
    return sum((a(n+s-j)-a(v+s-j)) << (j-1)
               for j in range(1, BITS+1)) % MOD


def valuation(x):
    assert x % MOD  # The known bits include a one.
    return (x & -x).bit_length()-1


def residual(s, target, digits=96):
    """Enclose T(s)-target, using only integer and rational arithmetic."""
    i, l = n+s, v+s
    z = sum((a(i+j)-a(l+j)) << (digits-j) for j in range(digits))
    den = 2 << digits
    # Each omitted tail at y, scaled by den, lies in [0,y+digits+1].
    return (Fraction(z-l-digits-1, den)-target,
            Fraction(z+i+digits+1, den)-target)


def certify(label, interval, sign, b):
    lo, hi = interval
    if sign < 0:
        lo, hi = -hi, -lo
    assert Fraction(1, b+1) < lo <= hi < Fraction(1, b)
    print(f"1/{b+1} < {label} < 1/{b}")


def main():
    assert X <= K and 100*K <= 103*X and (n-v) % 4 == 0
    i, l = n-1-K, v-1-K
    assert (i, l) == (6713731, 6380551)
    assert (a(i), a(l)) == (3356865, 3080252)
    assert (a(i)-a(l)) % 2
    H = U//8
    assert 8*H == U and H < t <= U
    # The tightest lower and upper bounds occur at opposite ends.
    assert K-9*H >= BITS and K+9*H+5 <= l < i <= 2*(K-9*H)+2
    assert all(a(y-j) % 2 == 0 for y in (n, v) for j in range(1, 10))
    assert 2*a(n)+a(n+1) == 2*a(v)+a(v+1) == 9603324
    assert a(n)-a(v) == 111060
    assert prefix(2) == 4*prefix(0) % MOD
    levels = tuple(1+valuation(prefix(s)) for s in range(3))
    assert levels == (7, 3, 9)
    print(f"K={K}, fixed signed positions +{i}, -{l}, levels {levels}")

    d = valuation(prefix(0)+J)
    assert d == valuation(J) == 3 and d < 7*H
    assert valuation(prefix(U)+J_U) == U-t == 4
    assert (n+t, v+t) == (11076941, 10743761)
    base = residual(0, J)
    certify("147384 - T(0)", base, -1, 43950)
    certify("T(U) + 141160", residual(U, J_U), 1, 6003)
    certify("-101241/2 - T(-4)", residual(-d-1, Fraction(-101241, 2)),
            -1, 703214)
    certify("T(t-1) - 348833/2", residual(t-1, Fraction(348833, 2)),
            1, 192122)
    shifted = residual(t, 541025)
    certify("T(t) - 541025", shifted, 1, 96061)

    # (1+2^t)T(0) = T(0)+T(t)+P(t)-2^t P(0).
    # The last two terms are an exact integer, so the low bits
    # certify parity without computing a 168884-bit multiplier.
    assert (J+541025+prefix(t)) % 2 == 1
    certify("nearest odd integer - (1+2^t)T(0)",
            tuple(x+y for x, y in zip(base, shifted)), -1, 81019)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    main()
