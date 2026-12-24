"""Check the saved witnesses independently by trial division and exact sums."""
import csv
from functools import cache
from math import isqrt
from pathlib import Path

limit = 102000
flags = bytearray([1]) * (limit + 1)
for d in range(2, isqrt(limit) + 1):
    if flags[d]:
        for j in range(d * d, limit + 1, d):
            flags[j] = 0
primes = [p for p in range(2, limit + 1) if flags[p]]


@cache
def phi(n):
    assert 3 <= n < limit**2
    a = n
    for p in primes:
        if p * p > n:
            break
        if n % p == 0:
            a -= a // p
            while n % p == 0:
                n //= p
    return a - a // n if n > 1 else a


def a(n):
    return phi(n) // 2


def label(n, bit):
    return sum(a(n - i) << i for i in range(bit)) % (1 << bit)


def valuation(z):
    assert z
    return (z & -z).bit_length() - 1


def tail(n, length):
    return sum(a(n + i) << (length - i) for i in range(1, length + 1))


def check(row):
    j, i, hits, centers, pairs, under, n, m, K, M, upper = map(int, row)
    X = 1 << j
    assert hits >= centers >= 2 and 0 < pairs <= centers * (centers - 1) // 2
    assert 0 <= under <= pairs and (under > 0) == (upper < (1 << 92))
    assert n != m and 4 <= M <= 20
    assert valuation((n - m) // 98) == M - 1
    for e in (n, m):
        q, rem = divmod(e + 1, 98)
        assert not rem and q % 4 == 3 and X <= e and 5 * e < 6 * X
        assert phi(q) == q - 1 and phi(e) == e - 1
        assert K + 3 <= e - 1 - K and e + 1 - K <= 2 * K + 2
        assert label(e - 1, 3) == 0
        assert valuation(a(e)) == valuation(a(e + 1)) == 1
        assert valuation(a(e) + a(e + 1)) == 2
        assert (label(e, 2) - label(e - 1, 2)) % 4 == 2
        assert (label(e + 1, 3) - label(e, 3)) % 8 == 4
    deltas = [label(n + t, M + 1) - label(m + t, M + 1) for t in (-1, 0, 1)]
    assert deltas[0] == 0
    assert valuation(deltas[1]) == valuation(deltas[2]) == M - 1
    assert valuation(deltas[2] - deltas[1]) == M
    assert (n + i - K) % 20 == 11 and phi(n + i - K) == n + i - K - 1
    assert a(n + i - K) % 2 == 1 and a(n + 1 - i - K) % 2 == 0
    assert a(m - K) % 2 == a(m + 1 - K) % 2 == 0
    gap = abs(tail(n + i, 72 - i) - tail(m + i, 72 - i)) << i
    assert upper == (gap + 2 * X) << (20 - M)
    # Separately bound the true difference with 128 terms per endpoint.
    fine = abs(tail(n + i, 128) - tail(m + i, 128))
    assert fine + X <= upper << (128 + M - 92)
    return j, i


def load(filename):
    with Path(__file__).with_name(filename).open() as handle:
        reader = csv.reader(handle, delimiter='\t')
        next(reader)
        return [tuple(map(int, row)) for row in reader]


if __name__ == '__main__':
    best = load('cross_gain.tsv')
    assert [check(row) for row in best] == [
        (j, i) for j in range(20, 34) for i in (0, 1)
    ]
    small = load('cross_gain_under_one.tsv')
    for row in small:
        check(row)
        assert row[-1] < 1 << 92
    assert len({tuple(sorted(row[6:8])) for row in small}) == len(small)
    assert len(small) == sum(row[5] for row in best)
    for row in best:
        matches = [hit for hit in small if hit[:6] == row[:6]]
        assert len(matches) == row[5]
        if matches:
            assert row in matches and min(hit[-1] for hit in matches) == row[-1]
    print(f'Checked {len(best)} best rows and all {len(small)} reported pairs below one.')
