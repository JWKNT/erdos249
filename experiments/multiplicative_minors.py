"""Exact finite tests for the determinant and exceptional factor.

A=1, p=5 exercise the identities alone. These small parameters do not
model the large-Y placement of the indices in the parity bands.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import gcd, prod


@lru_cache(None)
def phi(n):
    assert n >= 1
    m = n
    p = 2
    while p * p <= n:
        if n % p == 0:
            m -= m // p
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p + 2
    return m - m // n if n > 1 else m


def test(shifts, nu):
    p = 5
    cols = (-1, *shifts)
    b = {l: p * (1 + l % 2) - l for l in cols}
    k = {(j, l): b[l] + j for j in shifts for l in cols}
    R = prod(k.values())
    Q = prod(q for q in range(2, max(k.values()) + 1) if R % q == 0 and phi(q) == q-1)
    D = Q * R
    cofactor = defaultdict(int)
    for perm in permutations(cols):
        sign = (-1)**sum(x > y for r, x in enumerate(perm) for y in perm[r+1:])
        cells = [k[j,l] for j,l in zip(shifts, perm[1:])]
        u = prod(cells)
        assert R % u == 0
        cofactor[perm[0], u] += sign * (R//u) * prod(map(phi,cells))
    cofactor = {key:c for key,c in cofactor.items() if c}
    for j in shifts:
        terms = defaultdict(Fraction)
        for (l,u), c in cofactor.items():
            h = k[j,l]
            terms[u*h] += Fraction(c * phi(h), h)
        assert not any(terms.values())  # (4)
    star = (-1, prod(k[j,j] for j in shifts))
    assert [key for key in cofactor if key[1] % p**len(shifts) == 0] == [star]
    T = 2 * (R//star[1]) * (Q//p)
    ell, rem = divmod(T*nu+1, p)
    assert rem == 0 and ell > max(k.values()) and phi(ell) == ell-1
    count = 0
    for i in shifts:
        g = b[-1] + i
        n = 2*(Q//p)*g*nu
        B = cofactor[star] * phi(Q*star[1]) * phi(g)
        for j in shifts:
            tt = 0
            for (l,u), c in cofactor.items():
                e = Q*u
                M = D//e*n + b[l]
                assert M % 2 == 1 and (M+j)*e == D*n+Q*u*k[j,l]
                h = k[j,l]
                exceptional = (l,u) == star and j == i
                assert gcd(Q,M+j) == gcd(Q,h) * (p if exceptional else 1)
                if exceptional:
                    assert M+j == g*p*ell
                tt += c * phi(e) * (phi(M+j)//2)
                count += 1
            assert tt == (-B*((ell-1)//2) if i == j else 0)  # (5)
    return count


def denominator_test():
    count = 0
    for T in range(2, 66, 2):
        for p in (3, 5, 7, 11, 13):
            if T % p == 0:
                continue
            for d in range(1, 129):
                step = pow(p, -1, T)
                m = 2*d*T
                divisor = 2*d
                for z in range(step, m, T):
                    if gcd(z,m) == 1:
                        divisor = gcd(divisor, z-1)
                B = 2*d//divisor  # smallest positive B satisfying all lift conditions
                assert B*T % d == 0
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    cases = [((0,),2), ((1,),1), ((0,1),9), ((0,2),8), ((1,2),6),
             ((0,1,2),47), ((0,1,3),48)]
    total = sum(test(*case) for case in cases)
    print(len(cases), "shift sets,", total, "multiplications,",
          sum(len(J)**2 for J, _ in cases), "coordinate identities")
    print(denominator_test(), "denominator tests")
