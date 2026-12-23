"""First finite width of the odd weighted equation at prime starts.

Requires python-flint. Starts are deterministic samples, not random draws.
All feasibility decisions use exact integers.
"""
import math
from functools import lru_cache
from flint import fmpz, fmpz_mat


def valuation(x):
    assert x > 0
    return (x & -x).bit_length()-1


@lru_cache(maxsize=200000)
def a(n):
    return int(fmpz(n).euler_phi())//2


def inspect(p, d, limit):
    assert p % 4 == 3 and a(p) % 2
    v0 = sum(a(p+j) << (d-j) for j in range(1, d+1))
    v = v0
    pair = None
    # When the neighboring a(p+i) are even and valuation(v0) < d, the
    # first usable offset is the first sufficiently low valuation at the other end.
    small = None
    for i in range(1, limit+1):
        v = 2*v - (a(p+i) << d) + a(p+d+i)
        if small is None and valuation(a(p+d+i)) <= valuation(v0):
            small = i
        if pair is None:
            g = math.gcd(v, v0)
            u, w = v//g, -(v0//g)
            if (u*a(p)+w*a(p+i)) % 2:
                assert u*v0+w*v == 0
                pair = i
            else:
                # The row tested so far, after division
                # by the fixed power of two, has the prescribed parity.
                assert v % (1 << valuation(v0)) == 0
                assert (v >> valuation(v0)) % 2 == a(p+i) % 2
        if pair is not None and small is not None:
            break
    return pair or limit+1, small or limit+1


def check_kernel(p, d, limit, j):
    """Recompute the columns directly and check feasibility at the boundary."""
    row = [sum(a(p+i+r) << (d-r) for r in range(1, d+1))
           for i in range(min(j, limit)+1)]
    for s in sorted({min(j, limit), min(j-1, limit)}):
        if s == 0:
            continue
        column = fmpz_mat([[v] for v in row[:s+1]])
        reduced, transform = column.hnf(transform=True)
        assert abs(transform.det()) == 1 and reduced == transform*column
        assert reduced[0, 0] and all(reduced[i, 0] == 0 for i in range(1, s+1))
        odd = any(sum(int(x)*a(p+i) for i, x in enumerate(y)) % 2
                  for y in transform.tolist()[1:])
        assert odd == (s == j)


def starts(m, size):
    X = 1 << m
    for j in range(size):
        p = X + (X*j)//size
        p += (3-p) % 4
        while not fmpz(p).is_prime():
            p += 4
        assert p < X+(X*(j+1))//size
        yield p


def main():
    limit = 40
    size = 2048
    print("bits depth size median_offset censored match_among_both_observed both_observed")
    for m in (16, 20, 24, 32, 40):
        d = 2*m
        count = 128 if m == 16 else size
        pairs = []
        for p in starts(m, count):
            pair = inspect(p, d, limit)
            check_kernel(p, d, limit, pair[0])
            pairs.append(pair)
        both = [(i,j) for i,j in pairs if max(i,j) <= limit]
        offsets = sorted(i for i,j in pairs)
        print(m, d, count, offsets[(count-1)//2], sum(i > limit for i in offsets),
              sum(i==j for i,j in both), len(both), flush=True)


if __name__ == '__main__':
    main()
