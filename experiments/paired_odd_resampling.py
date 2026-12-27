"""Exact finite identities from paired-odd-resampling.md, independent of prime asymptotics."""

from math import gcd

from paired_disjoint import PI, value
from paired_power import phi


def check_permutations():
    pairs = fibers = 0
    for level in range(3, 13):
        modulus = 1 << level
        for b in range(2, level):
            size = 1 << (level - b)
            inverses = [(z, pow(1 + (z << b), -1, modulus))
                        for z in range(1, size, 2)]
            for r in range(3, modulus, 4):
                fibers += 1
                outputs = set()
                for z, inverse in inverses:
                    x1, x2 = r * inverse % modulus, 1 + (z << b)
                    assert x1 % 4 == 3 and x1 * x2 % modulus == r
                    assert x2 % 8 == (5 if b == 2 else 1)
                    u = ((x1 - 1) // 2) * z % size
                    assert u * x2 % size == z * (r // 2 - (z << (b - 1))) % size
                    assert u & 1
                    outputs.add(u)
                    pairs += 1
                assert len(outputs) == size // 2
    print("product classes by level and valuation", fibers, "pairs", pairs)


def check_proper_divisors():
    for n in range(2, 10002):
        totient = phi(n)
        v = (totient & -totient).bit_length() - 1
        observed = value(n)
        for j in (1, 2, 5, 9):
            modulus = 1 << (v + j)
            known = n % (2 * modulus)
            if n % 2 == 0:
                known //= 2
            for p in (3, 5, 7):
                if n % p == 0:
                    known = known * (p - 1) * pow(p, -1, modulus) % modulus
            known -= int(gcd(n, PI) == 1)
            assert (known - totient - observed) % modulus == 0
            assert (known - observed) % (2 << v) == 1 << v
    print("proper-divisor arguments", 10000, "depths per argument", 4)


if __name__ == "__main__":
    check_permutations()
    check_proper_divisors()
