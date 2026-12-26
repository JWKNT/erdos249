"""Finite checks of the rank, Laurent inverse and exact isolation in (4).

Run python3 -B experiments/multiplicative_inverse.py from the project root.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import lcm
from random import Random


@lru_cache(None)
def a(n):
    """Compute the half-totient directly by trial division."""
    assert n >= 3
    phi = n
    p = 2
    while p*p <= n:
        if n % p == 0:
            phi -= phi//p
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p+2
    if n > 1:
        phi -= phi//n
    return phi//2


def rank(d, modulus, values, factors):
    """Reduce columns of (1) against previously normalized pivots."""
    H = 33*d
    monomial = [1]*(H+d)
    for n in range(2, H+d):
        p = factors[n]
        monomial[n] = values[p]*monomial[n//p] % modulus
    w = [0]*3 + [a(n)*monomial[n] % modulus for n in range(3, H+d)]
    pivots = {}
    for start in range(3, H+1):
        column = w[start:start+d]
        for j in range(d):
            c = column[j]
            if not c:
                continue
            if j not in pivots:
                inv = pow(c, -1, modulus)
                pivots[j] = [v*inv % modulus for v in column]
                break
            for k in range(j, d):
                column[k] = (column[k]-c*pivots[j][k]) % modulus
        if len(pivots) == d:
            break
    return len(pivots)


def check_ranks():
    rng = Random(249)
    count = 0
    for d in range(1, 25):
        H = 33*d
        factors = [0]*(H+d+1)
        primes = []
        for p in range(2, H+d+1):
            if not factors[p]:
                primes.append(p)
                for n in range(p, H+d+1, p):
                    factors[n] = p
        for modulus in (2, 3, 5, 7, 11, 13, 17, 29, 59, 257):
            cases = {
                "ones": {p: 1 for p in primes},
                "units": {p: rng.randrange(1, modulus) for p in primes},
                "cutoff": {p: rng.randrange(1, modulus) if p*p <= H else 0
                           for p in primes},
            }
            for name, values in cases.items():
                assert rank(d, modulus, values, factors) == d, (d, modulus, name)
                count += 1
    print(count, "full-rank specializations")


# A vector indexed by the columns C_l has integer coefficients on (l, [u]).
# Fractions encode the monomials [u], so [u][v] has key u*v.
def combine(*terms):
    """Return the sum of c [v] times each vector."""
    out = defaultdict(int)
    for c, v, vector in terms:
        for (start, u), z in vector.items():
            out[start, u*v] += c*z
    return {key: z for key, z in out.items() if z}


def multiply(vector):
    """Multiply the two-row matrix by a Laurent vector exactly."""
    rows = []
    for j in (0, 1):
        row = defaultdict(int)
        for (start, u), z in vector.items():
            row[u*(start+j)] += z*a(start+j)
        rows.append({v: c for v, c in row.items() if c})
    return rows


def inverse():
    r = Fraction(4, 3)
    C = {k: {(k, Fraction(1)): 1} for k in range(3, 10)}
    D = {}
    for k in range(5, 11):
        terms = []
        for start in range(3, k):
            power = r**(k-1-start)
            terms.extend([(1, power, C[start]), (-a(start), power*start/3, C[3])])
        D[k] = combine(*terms)
        assert multiply(D[k]) == [{}, {k: a(k), 3*r**(k-3): -1}]

    q3 = combine((1, Fraction(1, 3), D[6]))
    q4 = combine((1, Fraction(1, 4), D[8]))
    q5 = combine((1, 1/(3*r**2), D[10]), (-1, 2/(3*r**2), D[5]))
    assert multiply(q3) == [{}, {2: 1, r**3: -1}]
    assert multiply(q4) == [{}, {2: 2, r**4: -1}]
    assert multiply(q5) == [{}, {2: 1, r**5: -1}]

    linear = combine((2, r**-3, q3), (-1, r**-3, q4))
    quadratic = combine((1, r**-3, q5), (-1, r**-3, q3))
    assert multiply(linear) == [{}, {r: 1, 1: -2}]
    assert multiply(quadratic) == [{}, {1: 1, r**2: -1}]
    three = combine((-1, 1, quadratic), (-1, r, linear), (-2, 1, linear))
    assert multiply(three) == [{}, {1: 3}]

    # D[7] has second coordinate 3[7] - [3]r^4.
    e2 = combine((1, 7/(3*r**4), three), (-1, 1/(3*r**4), D[7]))
    e1 = combine((1, Fraction(1, 3), C[3]), (-1, r, e2))
    assert multiply(e1) == [{1: 1}, {}]
    assert multiply(e2) == [{}, {1: 1}]
    print("A B = I_2, column sizes", len(e1), len(e2))
    return e1, e2


def check_isolation(B):
    # The short inverse uses arguments through 10, so p=11 is absent.
    p = 11
    for i in (0, 1):
        k = p-i+(1-i)
        z = combine((-a(k), k, B[1-i]))
        b = [{}, {}]
        b[1-i] = {k: -a(k)}
        assert multiply(z) == b
        indices = {u*(start+j) for start, u in z for j in (0, 1)}
        indices.add(Fraction(k))
        radical = 2*3*5*7
        N = radical*lcm(*(v.numerator for v in indices))
        assert N % 4 == 0 and N % p != 0
        assert all((N/v) % radical == 0 for v in indices)
        slopes = {(start, u): int(N/u) for start, u in z}
        assert all(s*u == N for (start, u), s in slopes.items())
        for n in (1, 2, 9):
            for j in (0, 1):
                total = a(N*n+p-i+j)
                total += sum(c*a(slopes[start, u]*n+start+j)
                             for (start, u), c in z.items())
                assert total == (a(N*n+p) if i == j else 0), (i, j, n)
        print("verified (4) for i =", i, "N =", N, "n = 1, 2, 9")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check_ranks()
    check_isolation(inverse())
