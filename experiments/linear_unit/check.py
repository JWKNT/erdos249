"""Exact arithmetic for cycle.md, including the cofactor tests."""
from math import gcd

L = 167567400
base = 281132670
A = (130, 124, 105, 99)
B = (0, 6, 0, 6)
C = (1, 1, 4, 2)
E = (1, -1, -1, 1)
rows = [
    (0, 2, 0, 21, 26, 102979, 61380, 1, 2*3*7*13, 12),
    (1, 3, 0, 99, 124, 22901, 13650, 1, 2*3*11*31, 60),
    (0, 1, 1, 62, 65, 34880, 20790, 10, 13*31, 60),
    (2, 3, 1, 33, 35, 81135, 48360, 15, 7*11, 30),
]


def factors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def phi(n):
    for p in factors(n):
        n -= n//p
    return n


def verify_rows(rows, base, L, A, B):
    for i, j, delta, m, n, x, y, req, avoid, value in rows:
        for h, c in [(i, m), (j, n)]:
            assert base+B[h]+delta*A[h] == x*c*A[h]
            assert L == y*c*A[h]
            assert all(req % p == 0 or avoid % p == 0 for p in factors(c))
            assert phi(req*c) == value*phi(req)
        assert x % req == y % req == 0
        for p in factors(avoid):
            if p <= 5:
                assert x % p and y % p == 0


if __name__ == "__main__":
    verify_rows(rows, base, L, A, B)
    assert L == 8*27*25*7*11*13*31
    primes = [(2162957, 167567400, 1288980), (2267597, 167567400, 1351350),
              (669463, 41891850, 398970), (1420061, 83783700, 846300)]
    for (x, y, z), a, b, c in zip(primes, A, B, C):
        assert x*c*a == 398*a+base+b and y*c == z*c*a == L
        assert gcd(x, L) == 1
    for p in factors(L):
        assert sum(bool(z % p) for x, y, z in primes) <= int(p > 5)
    coeffs = [sum(e*phi(c)*(P[j]-(j == 0)) for P, e, c in zip(primes, E, C))
              for j in range(3)]
    assert coeffs == [-2*11752, 0, -2*7005]
    assert 167*100*2**20 > 101*L
    print("Four cofactor rows and all three weighted coefficients verified.")
