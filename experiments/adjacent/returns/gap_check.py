"""Finite checks of the boundary arithmetic in lift-gaps.md, Section 6."""
from math import gcd


def width(X):
    return (27*X)//10 - (24*X+9)//10


def slack(n, X):
    return n+2+(X*X).bit_length()-1-(24*X+9)//10


def check():
    # The first possible scale at which a positive slack could reappear
    # after the last positive one is excluded by monotonicity for X >= 4.
    X = 4
    for n in range(100, 100_001):
        while slack(n, X+1) > 0:
            X += 1
        assert 1 <= slack(n, X) <= 3
        peak = max(width(Y) for Y in range(X-6, X+1))
        assert all(1 <= slack(n, Y) <= 21
                   for Y in range(X-6, X+1) if width(Y) == peak)

    cases = 0
    for q in range(1, 64, 2):
        for C in range(1, 2*q, 2):
            g = gcd(q, C)
            for r in range(-15, 16, 2):
                d = g // gcd(g, r)
                k = d.bit_length()-1
                # No nonzero numerator one place below the threshold.
                assert all(r*t % g for t in range(1, 1 << k))
                assert 1 << k <= d < 2 << k and r*d % g == 0
                for F in range(1, 22):
                    half = 1 << (F-1)
                    mod = 2*half
                    w = (half-r*d)*pow(C, -1, mod) % mod
                    if w >= half:
                        w -= mod
                    assert abs(w) < half
                    # Both phase errors can be corrected in steps of g/q.
                    assert (C-q) % (2*g) == 0
                    assert (C*w+r*d-half*q) % (mod*g) == 0
                    cases += 1
    print(f"{cases} phase checks, 99901 scale checks")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    check()
