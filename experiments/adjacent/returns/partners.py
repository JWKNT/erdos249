"""Finite checks of common odd partners in chen-slopes.md, using integers only."""
from functools import lru_cache


@lru_cache(None)
def a(n):
    assert n >= 3
    value, remaining, p = n, n, 2
    while p * p <= remaining:
        if remaining % p == 0:
            value -= value // p
            while remaining % p == 0:
                remaining //= p
        p += 1
    if remaining > 1:
        value -= value // remaining
    assert value % 2 == 0
    return value // 2


def level(z):
    assert z != 0
    return (z & -z).bit_length()


def check_pair(n, v):
    assert n > v
    d = a(n) - a(v)
    assert d and a(n+1) - a(v+1) == -2*d
    # This is the prefix difference modulo 2^64. No higher bits
    # are needed once each level is certified to be at most 64.
    p = sum((a(n-j) - a(v-j)) << (j-1) for j in range(1, 65))
    levels = tuple(map(level, (p, 2*p+d, 4*p)))
    m, r, last = levels
    assert r < m and last == m+2 <= 64
    # Bound the remainder of each nonnegative exiting tail after
    # scaling by 2^64 by (n + 1 + 64 + 2) / 2.
    t = sum((a(n+1+j) - a(v+1+j)) << (64-j) for j in range(1, 65))
    assert 2*abs(t) > n+67
    return levels


def check_partner(X, K, i, others, W):
    assert X <= K and 100*K <= 103*X
    for n in (i, *others):
        assert 24*X <= 10*n <= 27*X
        assert 2*a(n) + a(n+1) == W
        pos = n-1-K
        assert K+5 <= pos <= 2*K+2
        assert a(pos) % 2 == int(n == i)
    assert 64 <= K
    return [check_pair(max(i, j), min(i, j)) for j in others]


def main():
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    centers = [153879, 154011, 157856, 158738]
    for i, j, k in zip(centers, centers[1:], centers[2:]):
        assert (a(j)-a(i))*(k-j) < (a(k)-a(j))*(j-i) < 0
    for i, K in zip(centers, [58792, 58812, 58793, 58814]):
        others = [j for j in centers if j != i]
        levels = check_partner(58792, K, i, others, 124008)
        print(f"odd center {i}, K={K}, levels vs {others}: {levels}")
        if i == 158738:
            assert levels == [(5, 2, 7)] * 3

    # Only the comparisons with the distinguished center are claimed here.
    others = [997857, 1002558, 1022985, 1037444, 1064168,
              1077153, 1098915, 1100454, 1108107]
    levels = check_partner(410410, 410442, 985086, others, 793296)
    assert levels == [(3, 2, 5)] * 9
    print("odd center 985086, K=410442, nine partners all at (3, 2, 5)")


if __name__ == "__main__":
    main()
