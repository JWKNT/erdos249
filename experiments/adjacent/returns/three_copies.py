"""Independent check of the three copies in chen-frequency.md with 96 terms."""
from fractions import Fraction

from partners import a, check_pair


def main():
    i, l = 12540623, 12061823
    assert (a(i), a(l)) == (6270311, 5676144)
    assert (a(i)-a(l)) % 2 == 1
    assert i-l == 478800
    for K, levels, A, J, residue in [
        (8388613, (6, 4, 8), 200136, 105638, 6),
        (8983614, (7, 2, 9), 59994, 70074, 26),
        (9978990, (7, 5, 9), -95760, 6948, 4),
    ]:
        assert K+5 <= l < i <= 2*K+2
        n, v = i+1+K, l+1+K
        assert check_pair(n, v) == levels
        assert a(n)-a(v) == A
        assert J % 32 == residue != 0
        numerator = sum((a(n+j)-a(v+j)) << (96-j) for j in range(96))
        # The two omitted positive tails at x are each at most (x+97)/2^97.
        low = Fraction(numerator-v-97, 1 << 97) - J
        high = Fraction(numerator+n+97, 1 << 97) - J
        assert Fraction(-1, 8) < low <= high < 0
        print(f"K={K} n={n} v={v} levels={levels} A={A} J={J} residue={residue}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    main()
