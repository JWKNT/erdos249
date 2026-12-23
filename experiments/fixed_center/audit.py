"""Check all reported triples directly. Recompute the five smallest scans."""
import csv
import itertools
from functools import lru_cache
from pathlib import Path

root = Path(__file__).parent


def data(name):
    with (root / name).open() as f:
        rows = csv.reader(f, delimiter='\t')
        next(rows)
        return [tuple(map(int, row)) for row in rows]


@lru_cache(None)
def a(n):
    assert n >= 3
    result = n
    d = 2
    while d*d <= n:
        if n % d == 0:
            result -= result // d
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        result -= result // n
    return result // 2


def sign(i):
    return 1 if i > 0 else -1


def label(i, s):
    return sum(a(abs(i)-j) << j for j in range(2*s)) * sign(i)


def brute(s):
    x = 1 << s
    center = 5*x//2
    modulus = x*x
    target = (modulus//2 - label(center, s)) % modulus
    values = {e: label(e, s) % modulus for e in range(11*x//5+1, 14*x//5+1)
              if e != center}
    hits = []
    for j, i in itertools.combinations(values, 2):
        u, v = values[i], values[j]
        for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
            if (si*u + sj*v) % modulus == target:
                hits.append((si*i, sj*j))
    return sorted(hits)


triples = data('triples.tsv')
summary = data('counts.tsv')
assert [line[0] for line in summary] == list(range(8, 27))
assert len(triples) == sum(row[1] for row in summary)
for s, total, odd, start, unit in summary:
    rows = [row for row in triples if row[0] == s]
    x = 1 << s
    keys = [(row[2], row[3]) for row in rows]
    assert len(set(keys)) == len(keys) == total
    assert sum(bool(row[4]) for row in rows) == odd
    assert sum(row[4] == x for row in rows) == start
    assert sum(bool(row[6]) for row in rows) == unit
    if s <= 12:
        assert brute(s) == sorted(keys)
    for _, c, i, j, k, f0, ku in rows:
        assert c == 5*x//2 and 11*x < 5*abs(j) < 5*abs(i) <= 14*x
        assert c not in (abs(i), abs(j)) and a(c) == x//2
        assert sum(label(t, s) for t in (c, i, j)) % (x*x) == x*x//2
        assert x <= k <= 21*x//20 and f0 % 2
        for d in range(x, k+1):
            f = sum(sign(t)*a(abs(t)-d) for t in (c, i, j))
            assert (f == f0 if d == k else f % 2 == 0)
        if ku:
            assert k <= ku <= 21*x//20
            assert abs(sum(sign(t)*a(abs(t)-ku) for t in (c, i, j))) == 1
print(f"Verified {len(triples)} triples and first odd depths. Full scans agree for s=8,...,12.")
