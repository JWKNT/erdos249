"""Check the repeated strict pair in chen-four-digits.md with exact arithmetic."""
from fractions import Fraction

from partners import a, check_pair

X, K, H = 4189210, 4189215, 183280
n, v, d = 10602398, 10473038, 14389
t = U = 8 * H
digits = 96


def tail(s):
    """Return a closed interval containing T(s)."""
    i, l = n+s, v+s
    numerator = sum((a(i+j)-a(l+j)) << (digits-j) for j in range(digits))
    denominator = 2 << digits
    return (Fraction(numerator-l-digits-1, denominator),
            Fraction(numerator+i+digits+1, denominator))


def difference(s, target):
    lo, hi = tail(s)
    left, right = tail(s+d)
    return left-hi-target, right-lo-target


def main():
    b = (5*X+1)//2
    assert b <= v < v+d < n < n+d <= b+H and (n-v) % 4 == 0
    i, l = n-1-K, v-1-K
    assert X <= K and 100*K <= 103*X
    assert (i, l) == (6413182, 6283822) and (a(i)-a(l)) % 2
    assert K+9*H+5 <= l < i <= 2*K+2
    assert check_pair(n, v) == (5, 1, 7)
    assert check_pair(n+d, v+d) == (5, 4, 7)
    print(f"Positions +{i}, -{l}. Levels (5, 1, 7) and (5, 4, 7).")
    for s, target in [(0, 5374), (d, -14586)]:
        lo, hi = tail(s)
        assert target < lo <= hi < target + Fraction(1, 8)

    # Both entering prefixes have valuation four from their levels.
    assert -14586 - 5374 == -19960 and -19960 % 16 == 8
    assert 5374 % 4 == -14586 % 4 == 2
    # P(s) mod 2 is just the last increment mod 2.
    assert all((a(n+s-1)-a(v+s-1)) % 2 == 0 for s in (0, d, t, t+d))
    first = difference(0, -19960)
    second = difference(t, -131203)
    assert Fraction(1, 577) < first[0] <= first[1] < Fraction(1, 576)
    assert Fraction(-1, 578) < second[0] <= second[1] < Fraction(-1, 579)
    # The integer prefix terms are even. The two targets sum to an odd number.
    lower, upper = (x+y for x, y in zip(first, second))
    assert Fraction(1, 199302) < lower <= upper < Fraction(1, 199301)
    print(f"(2^{d}-1)(1+2^{t})T is above an odd integer by (1/199302, 1/199301).")
    lo, hi = difference(t-1, Fraction(-298151, 2))
    assert Fraction(-1, 1156) < lo <= hi < Fraction(-1, 1157)
    print("Translated tail difference is within 1/1156 of -298151/2.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    main()
