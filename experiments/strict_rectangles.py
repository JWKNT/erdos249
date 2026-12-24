"""Integer checks for strict-rectangles.md. Run python3 -B experiments/strict_rectangles.py."""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import sys

from mersenne_square import totients
from mobius_square import mobius

sys.path.insert(0, str(Path(__file__).parent / "adjacent" / "returns"))
from partners import a, check_partner, level


def geometric(i, m, bits):
    """Truncate the positive series for 2^(i-2)/(2^m-1) modulo one."""
    pos = m - (i-2) % m
    acc = 0
    while pos <= bits:
        acc += 1 << (bits-pos)
        pos += m
    return acc


def rectangle(n, v, A, D, mu, phi, bits=104):
    """Enclose the centered residue of (2^(n-2)-2^(v-2)) (U_D-B(A,D))."""
    unit = 1 << bits
    acc = err = 0
    for d in range(1, D+1):
        if not mu[d]:
            continue
        den = ((1 << d)-1)**2
        for i, sign in ((n, 1), (v, -1)):
            rem = pow(2, i-2+d, den)
            acc += mu[d]*sign*((rem << bits)//den)
        # The difference of two discarded parts has magnitude at most one.
        err += 1
        for j in range(1, A+1):
            m = j*d
            acc -= phi[j]*mu[d]*(geometric(n, m, bits)-geometric(v, m, bits))
            err += phi[j]
    z = (acc + unit//2) % unit - unit//2
    assert abs(z) + err < unit//2
    return Fraction(z-err, unit), Fraction(z+err, unit)


def check_small():
    phi = totients(32)
    mu, _ = mobius(32)
    for A, D in [(1, 1), (4, 8), (13, 6), (6, 13), (21, 22)]:
        U = sum(Fraction(mu[d] << d, ((1 << d)-1)**2) for d in range(1, D+1))
        B = sum(Fraction(phi[j]*mu[d], (1 << (d*j))-1)
                for j in range(1, A+1) for d in range(1, D+1))
        for n, v in [(100, 96), (247, 107), (1901, 1801)]:
            z = ((1 << (n-2))-(1 << (v-2)))*(U-B)
            z = (z+Fraction(1, 2)) % 1 - Fraction(1, 2)
            lo, hi = rectangle(n, v, A, D, mu, phi)
            assert lo <= z <= hi


def verify(exponent, n, v, K, J):
    X = 1 << exponent
    assert (n-v) % 4 == 0
    (levels,) = check_partner(X, K, n, [v], 2*a(n)+a(n+1))
    P = sum((a(n-j)-a(v-j)) << (j-1) for j in range(1, 65))
    depth = level(P+J)-1
    assert levels[0] < depth < 64 and level(P) == level(J)
    # Independent enclosure of T-J via a short forward window.
    bits = 104
    t = sum((a(n+j)-a(v+j)) << (bits-j) for j in range(bits)) - (J << (bits+1))
    lo, hi = Fraction(t-v-bits-1, 2 << bits), Fraction(t+n+bits+1, 2 << bits)
    assert -Fraction(1, 8) < lo < hi < Fraction(1, 8) and lo*hi > 0

    s = isqrt(301*X//200)+1
    mu, _ = mobius(2*s-1)
    while s % 2 == 0 or not mu[s]:
        s += 1
    assert 200*s*s > 301*X and s*s <= 4*X
    mu, _ = mobius(2*s-1)
    phi = totients(2*s-1)
    signs = []
    for A, D in ((2*s-1, s-1), (s-1, 2*s-1)):
        low, high = rectangle(n, v, A, D, mu, phi)
        assert low*high > 0 and low <= hi and high >= lo
        # Doubling and quadrupling stay strictly inside the centered interval.
        assert -Fraction(1, 2) < 4*low <= 4*high < Fraction(1, 2)
        signs.append('+' if low > 0 else '-')
    assert signs[0] == signs[1]
    if hi < 0:
        lo, hi = -hi, -lo
    k = 1 // hi
    assert Fraction(1, k+1) < lo <= hi < Fraction(1, k)
    print(f"X=2^{exponent} centers=({n},{v}) K={K} positions=({n-1-K},{v-1-K}) "
          f"levels={levels} J={J} d={depth} s={s} signs={''.join(signs)} "
          f"1/{k+1}<|T-J|<1/{k}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check all assertions.")
    check_small()
    verify(16, 168767, 168407, 65583, -40)
    verify(17, 323176, 315916, 131089, 364)
    verify(18, 675372, 656748, 262164, -1016)
    verify(19, 1309013, 1296593, 524289, 2968)
    verify(20, 2629796, 2617736, 1048581, -928)
    verify(21, 5241251, 5225243, 2097156, 55232)
    verify(22, 10826222, 10822538, 4194314, 24992)
