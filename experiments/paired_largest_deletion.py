"""Check dilations and lacunary frequencies from paired-largest-deletion.md."""

from math import gcd, isqrt

from paired_disjoint import PI, value
from paired_power import phi


def terms(n):
    result = []
    for d in range(2, isqrt(n)+1):
        if n % d:
            continue
        for r in {d, n//d}:
            if gcd(r, PI) == 1:
                result.append((r, phi(n//r)))
    return sorted(result)


def check():
    cases = 0
    for n in range(2, 5002):
        base = terms(n)
        assert sum(y for _, y in base) == value(n)
        if base:
            assert base[0][1] == max(y for _, y in base)
        for p in (3, 5, 7):
            if n % p == 0:
                continue
            expected = [(r, (p-1)*y) for r, y in base]
            if gcd(n, PI) == 1:
                expected.append((n, p-1))
            assert terms(n*p) == expected
            cases += 1
    print("dilation identities", cases)

    families = 0
    for bound in (8, 16, 32, 64, 128):
        for step in (1, 2, 7, 19, 73):
            for gap in range(1, 9):
                smaller = 0
                for p in reversed(range(bound//2 + 1, bound, 2)):
                    k = (p-1) << ((bound-p)*step*gap)
                    assert k > smaller
                    smaller += k
                families += 1
    print("frequency families (including composite odd multipliers)", families)


if __name__ == "__main__":
    check()
