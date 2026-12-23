"""Finite checks of the prime restrictions in even-nine.md."""
from itertools import product
from math import gcd, log, prod


def prime_list(n):
    return [p for p in range(5, n + 1)
            if all(p % d for d in range(2, int(p**0.5) + 1))]


def test_local():
    # Count actual pairs of nonzero residues and compare both Fourier terms.
    for ell in prime_list(23):
        for q, eps, r, h in product((1, 2), (-1, 1), range(1, ell), range(ell)):
            count = sum((r + eps*q*v - h) % ell == 0 for v in range(1, ell))
            ramanujan = ell-1 if h == r else -1
            assert count*ell == (ell-1) - ramanujan
            assert count == (r != h)


def test_conditions(k):
    primes = prime_list(int(4*log(k)))
    count = 0
    for b1, b2, eps, h in product((1, 2), (1, 2, 3, 6), (-1, 1),
                                  range(-150, 151)):
        q = 1 if b2 < 3 else 2
        if not h or (h-1-q) % 2 or any(b1*h == t or b2*h == eps*q*t
                                      for t in (k, k+1)):
            continue
        # Build p1's class and check independently using p2's class.
        W, r, constraints = 1, 0, []
        for role, t in product((1, 2), (k, k+1)):
            b, u = (b1, 1) if role == 1 else (b2, eps*q)
            ell = next(p for p in primes if p > max(b1, b2) and W*t*(b*h-u*t) % p)
            j = t * pow(b, -1, ell) % ell
            target = j if role == 1 else h - eps*q*j
            r += W * (((target-r)*pow(W, -1, ell)) % ell)
            W *= ell
            constraints.append((role, t, ell))
        s = (h-r) * pow(eps*q, -1, W) % W
        assert gcd(r*s, W) == 1 and W == prod(p for _, _, p in constraints)
        assert (r+eps*q*s-h) % W == 0
        for role, t, ell in constraints:
            assert ((b1*r if role == 1 else b2*s)-t) % ell == 0
        count += 1
    return count


if __name__ == "__main__":
    test_local()
    depths = (10**8, 10**9+1, 2**32, prod(prime_list(29))*6)
    print("Local factors verified through 23.")
    print(sum(map(test_conditions, depths)), "four-divisor systems checked.")
