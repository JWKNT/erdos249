"""Verify simultaneous strict returns. Standard Python, no third-party inputs."""
from functools import lru_cache
from math import gcd, prod


def split(n):
    # Deterministic Pollard rho, used only to find a divisor.
    for c in range(1, 200):
        x = y = 2
        for _ in range(40000):
            z = 1
            for _ in range(32):
                x = (x*x + c) % n
                y = (y*y + c) % n
                y = (y*y + c) % n
                z = z*(x-y) % n
            d = gcd(z, n)
            if 1 < d < n:
                return d
            if d == n:
                break
    raise ValueError("could not split", n)


@lru_cache(None)
def factors(n):
    """List prime factors including repetitions, certifying every prime."""
    assert n > 0
    if n == 1:
        return ()
    for p in range(2, 1000):
        if p*p > n:
            return (n,)
        if n % p == 0:
            return (p,) + factors(n//p)
    # Fermat tests only select candidates for an exact Lucas certificate.
    if all(pow(a, n-1, n) == 1 for a in (2, 3, 5, 7, 11)):
        primes = set(factors(n-1))
        for a in range(2, 200):
            if pow(a, n-1, n) == 1 and all(
                    pow(a, (n-1)//l, n) != 1 for l in primes):
                # This element has order n-1, proving n is prime.
                return (n,)
    d = split(n)
    assert n % d == 0
    return factors(d) + factors(n//d)


def prime(n):
    return factors(n) == (n,)


def a(n):
    f = factors(n)
    assert prod(f) == n
    for p in set(f):
        n -= n//p
    return n//2


def test(b, c, K, inc, levels):
    u, w = b-1-K, c-1-K
    assert K + 3 + len(inc) <= w < u <= 2*K + 2
    assert prime(w) or (w % 2 == 0 and prime(w//2))
    assert a(w) % 2 == 1 and a(u) % 2 == 0
    assert inc == [a(b+j)-a(c+j) for j in range(len(inc))]
    assert sum(z << (len(inc)-1-i) for i,z in enumerate(inc)) == 0
    before = sum((a(b-j)-a(c-j)) << (j-1) for j in range(1, levels[0]+1))
    P = [before]
    for z in inc:
        P.append(2*P[-1]+z)
    assert [(x & -x).bit_length() for x in P] == levels
    assert max(levels) < K
    print("start", b, "gap", b-c, "depth", K, "increments", inc, "levels", levels)


def check(n, K, x, y, extras):
    v = n-60
    assert (n+1) % 432 == 0 and (2*n+1) % 125 == 0
    u, r = (n+1)//432, (2*n+1)//125
    assert all(prime(p) for p in (u, 36*u-5, n, v, r, 25*r-24))
    test(n, v, K, [30, -60], [x, 2, x+2])
    test(2*n, 2*v, 2*K+1, [30, 0, -120], [y, 2, 3, y+3])
    for k,z in extras:
        b, c, D = k*(n+1)-1, k*(v+1)-1, k*(K+1)-1
        assert prime(b) and prime(c)
        j = (30*k & -(30*k)).bit_length()
        test(b, c, D, [30*k, -60*k], [z, j, z+2])
        if k == 4:
            test(b-1, c-1, D-1, [0, 120, -240], [z-1, z, 4, z+2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    check(42313428751856687, 18194774363253587, 3, 4, [(3, 4)])
    check(1562797385456687, 672002875673807, 3, 4, [(4, 6)])
