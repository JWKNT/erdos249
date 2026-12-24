"""Verify the ratios and sharp upper bounds in several-forms.md."""

from fractions import Fraction


def prime_support(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def phi(n):
    for p in prime_support(n):
        n = n // p * (p - 1)
    return n


def valuation(n):
    assert n
    return (n & -n).bit_length() - 1


def check(a, residues, expected, gains):
    b = a + 1
    assert phi(a) == phi(b)
    primes = sorted(set(prime_support(a)) | set(prime_support(b)))
    assert len(primes) == len(residues) + 1 and primes[0] == 2
    u, modulus = 1, 2
    for p, residue in zip(primes[1:], residues):
        u += modulus * ((-u - residue) * pow(modulus, -1, p) % p)
        modulus *= p
    assert phi(a * u) == phi(b * u)
    ratios = [Fraction(phi(b * (u + t)), (1 << t) * phi(a * (u + t)))
              for t in range(1, len(expected) + 1)]
    assert ratios == list(map(Fraction, expected))
    assert all(x.numerator % 2 and x.denominator % 2 for x in ratios)
    assert [valuation((1 - x).numerator) for x in ratios[1:]] == gains

    def budget(r):
        return sum((1 + (r - 2) // p) * valuation(p - 1)
                   for p in prime_support(a) if p > 2)

    r = len(ratios)
    assert budget(r) == r * r // 2
    assert budget(r + 1) < (r + 1)**2 // 2
    print(a, b, "u =", u, "ratios", *map(str, ratios),
          "next budget", budget(r + 1), "<", (r + 1)**2 // 2)


if __name__ == "__main__":
    check(495, [2, 3, 2, 4], ["1", "5/33", "1/5"], [2, 2])
    check(8448255, [2, 3, 2, 5, 6, 4, 6],
          ["1", "3/19", "1/5", "15/241", "5/123"], [4, 2, 1, 1])
