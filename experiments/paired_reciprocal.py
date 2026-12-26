"""Finite checks of reciprocal alignment (5) and the survivor formula (7).

Run with Python 3, without -O. Use the exact modulus and n interval with
smaller A, R, y and window lengths L. The gap 360 is a numerical example.
These parameters test the arithmetic, not the asymptotic gap or scan claims.
"""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, prod


G = 360
# X, A, R, y, L. Use H=1. At y=3 only D=2A is used so that each
# nonsmooth partner still has exactly one prime factor above y.
CASES = ((3_000_000_000, 22, 3, 3, 6), (3_000_000_000_000, 21, 4, 5, 8))


def primes_through(bound):
    marks = bytearray(b"\x01") * (bound + 1)
    for p in range(2, isqrt(bound) + 1):
        if marks[p]:
            marks[p*p::p] = bytes((bound - p*p) // p + 1)
    return [p for p in range(2, bound + 1) if marks[p]]


PRIMES = primes_through(isqrt(4 * max(case[0] for case in CASES)))


@lru_cache(None)
def factors(x):
    assert 1 <= x <= 4 * max(case[0] for case in CASES)
    result = []
    for p in PRIMES:
        if p*p > x:
            break
        if x % p == 0:
            exponent = 0
            while x % p == 0:
                x //= p
                exponent += 1
            result.append((p, exponent))
    if x > 1:
        result.append((x, 1))
    return tuple(result)


def phi(x):
    value = x
    for p, _ in factors(x):
        value -= value // p
    return value


def smooth_part(x, y):
    return prod(p**e for p, e in factors(x) if p <= y)


def modulus(A, y):
    result = 1
    for p in primes_through(y):
        power = 1
        while power * p <= 3 * A:
            power *= p
        result *= p * power**2
    return result


def proper_sum(q, v, X, y, counts):
    """Explicitly enumerate the proper divisors. Do not use q-1-phi(q)."""
    divisors = [1]
    for p, exponent in factors(q):
        assert p > y
        divisors = [d * p**e for d in divisors for e in range(exponent + 1)]
    total = 0
    for d in divisors:
        if 1 < d < q:
            assert d % 2 and q % d == 0 and q // d > y
            assert d * v * y <= 4 * X
            total += phi(d)
            counts["proper divisors"] += 1
    counts["nonzero U"] += bool(total)
    return total


def check(X, A, R, y, L):
    M = modulus(A, y)
    small = prod(primes_through(y))
    lo = (2585*A*X + 1000*M - 1) // (1000*M)
    hi = (2595*A*X) // (1000*M)
    # Exhaust the first n interval and sample three points of the larger X.
    sample = range(lo, hi + 1) if y == 3 else (lo, (lo + hi)//2, hi)
    assert lo < hi and L <= 2*R
    counts = Counter()
    print("X A R y L M n-range", X, A, R, y, L, M, (lo, hi))
    for D in range(2*A, 2*A + (1 if y == 3 else R)):
        left = set(range(A - 2*R, A - R))
        right = {D - i for i in left}
        indices = sorted(i for i in left | right if smooth_part(i, y) == i)
        weights = {i: (-1 if i in left else 1) * phi(i) for i in indices}
        profile = []
        for n in sample:
            assert 2585*A*X <= 1000*M*n <= 2595*A*X
            ends = {i: tuple(M*b//i - i + D for b in (n, n + G))
                    for i in indices}
            for i, (first, last) in ends.items():
                assert M % i == 0 and last - first == (M//i)*G
                assert 0 < first < last <= 4*X - L
            ordered = sorted(ends.values())
            assert G > L and all(a[1] + L < b[0] for a, b in zip(ordered, ordered[1:]))
            full = sparse = 0
            for j in range(1, L + 1):
                direct = [0, 0]
                surviving = [0, 0]
                formula = 0
                unmatched = []
                for i in indices:
                    k = D + j - i
                    assert 0 < k < 3*A
                    inputs = [t + j for t in ends[i]]
                    terms = [weights[i] * phi(x) for x in inputs]
                    for side in (0, 1):
                        direct[side] += terms[side]
                        # Search by equal scaled inputs, independently of D+j-i.
                        partners = [u for u in indices if u != i and
                                    u * (ends[u][side] + j) == i * inputs[side]]
                        assert partners == ([k] if k in ends else [])
                    if k in ends:
                        assert k != i and weights[i] * weights[k] < 0
                        assert M % (i*k*prod(p for p, _ in factors(i*k))) == 0
                        for side, b in enumerate((n, n + G)):
                            q = M*b//(i*k) + 1
                            other = ends[k][side] + j
                            assert inputs[side] == k*q and other == i*q
                            assert gcd(i*k, q) == 1
                            assert abs(terms[side]) == phi(i)*phi(k)*phi(q)
                            assert terms[side] + weights[k]*phi(other) == 0
                        if i < k:
                            counts["matches"] += 1
                            counts["noncoprime matches"] += gcd(i, k) > 1
                        continue

                    unmatched.append(i)
                    counts["survivors"] += 1
                    counts["left" if i in left else "right"] += 1
                    v = smooth_part(k, y)
                    p = k // v
                    assert p == 1 or (p > y and factors(p) == ((p, 1),))
                    counts["smooth k" if p == 1 else "rough prime in k"] += 1
                    assert M % (i*v*small) == 0
                    slope = M // (i*v)
                    U = []
                    for side, b in enumerate((n, n + G)):
                        q = slope*b + p
                        assert inputs[side] == v*q and gcd(q, v*small) == 1
                        U.append(proper_sum(q, v, X, y, counts))
                        surviving[side] += terms[side]
                    value = weights[i]*phi(v)*(slope*G - U[1] + U[0])
                    assert value == terms[1] - terms[0]
                    formula += value
                assert direct == surviving
                assert formula == direct[1] - direct[0]
                full = 2*full + direct[1] - direct[0]
                sparse += (1 << (L-j)) * formula
                counts["offsets"] += 1
                if n == lo:
                    profile.append(tuple(unmatched))
                else:
                    assert profile[j-1] == tuple(unmatched)
            assert full == sparse
            counts["windows"] += 1
            counts["nonintegral"] += full % (1 << L) != 0
            if n == lo:
                print("D indices survivor-counts first numerator",
                      D, indices, list(map(len, profile)), full)
    print(dict(sorted(counts.items())))
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    combined = sum((check(*case) for case in CASES), Counter())
    assert all(combined[key] for key in ("left", "right", "noncoprime matches",
                                         "smooth k", "rough prime in k", "nonzero U"))
    print("combined", dict(sorted(combined.items())))
