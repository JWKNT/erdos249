"""Independent checks of the published tables, using Python 3 and NumPy."""
from functools import lru_cache
from math import isqrt
from pathlib import Path

import numpy as np

here = Path(__file__).parent


def table(file):
    with (here / file).open() as stream:
        next(stream)
        return [tuple(map(int, line.split())) for line in stream]


@lru_cache(None)
def a(n):
    assert n >= 3
    v = n
    for p in range(2, isqrt(n)+1):
        if p*p > n:
            break
        if n % p == 0:
            v -= v // p
            while n % p == 0:
                n //= p
    if n > 1:
        v -= v // n
    return v // 2


def label(e, m):
    return sum(a(e-j) << j for j in range(m)) if e else 0


def parity(n):
    # For indices >= 7, a(n) is odd precisely at p^r or 2p^r, p = 3 mod 4.
    prime = np.ones(n+1, dtype=np.bool_)
    prime[:2] = False
    for p in range(2, isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = False
    odd = np.zeros_like(prime)
    odd[3::4] = prime[3::4]
    odd[6::8] = prime[3:n//2+1:4]
    for p in range(3, isqrt(n)+1, 4):
        if prime[p]:
            v = p*p
            while v <= n:
                odd[v] = True
                if 2*v <= n:
                    odd[2*v] = True
                v *= p
    return odd


def gap(mask):
    padded = np.pad(~mask, 1, constant_values=False)
    edges = np.flatnonzero(padded[1:] != padded[:-1])
    sizes = edges[1::2] - edges[::2]
    if not sizes.size:
        return 0, 0
    i = sizes.argmax()
    return int(sizes[i]), int(edges[2*i])


bands = table('bands.tsv')
patterns = table('hits.tsv')
units = table('units.tsv')
X = 2**25-1
odd = parity(2*X+2)
exists = np.zeros(X+1, dtype=np.bool_)
assert [row[0] for row in bands] == list(range(4, 50))
assert len(patterns) == len(set(row[:4] for row in patterns)) == sum(
    sum(row[3:6]) for row in bands)
for m, B, C, single, minus, plus, h0, hm, hp, num, un, run, start in bands:
    assert (B, C) == (isqrt(2**m-1)+1, isqrt(2**(m+1)-1))
    rows = [r for r in patterns if r[0] == m]
    assert [sum(r[3] == s for r in rows) for s in (0, -1, 1)] == [single, minus, plus]
    hit = np.zeros((3, C-B+1), dtype=np.bool_)
    for _, e, f, s, l, r, count, first, value in rows:
        assert (s == 0 and f == 0) or (s in (-1, 1) and e < f)
        assert (l, r) == (max(B, max(e, f)//3), min(C, (e-3)//2)) and l <= r
        assert (label(e,m)+s*label(f,m)) % (2**m) == 2**(m-1)
        qualifies = odd[e-r:e-l+1][::-1]
        if f:
            qualifies = qualifies ^ odd[f-r:f-l+1][::-1]
        assert count == qualifies.sum()
        if count:
            assert first == l + qualifies.argmax()
            assert value == a(e-first) + (s*a(f-first) if f else 0)
        else:
            assert first == value == 0
        hit[s,l-B:r-B+1] |= qualifies
    assert [hit[s].sum() for s in (0, -1, 1)] == [h0, hm, hp]
    mask = hit.any(axis=0)
    assert num == mask.sum()
    exists[B:C+1] = mask
    length, pos = gap(mask)
    assert (run, start) == (length, B+pos if length else 0)
    assert un == sum(u[1] == m for u in units)

for k, m, e, f, u, v in units:
    assert m == (k*k).bit_length()-1 and u == -v and abs(u) == 1
    assert 2*k+3 <= e < f <= 3*k+2
    assert u*a(e-k)+v*a(f-k) == 1
    assert (u*label(e,m)+v*label(f,m)) % (2**m) == 2**(m-1)
    assert u*a(e-k+1)+v*a(f-k+1) != 0
assert sorted((k, 2**m, e, f, u, v) for k, m, e, f, u, v in units
              if k <= 2**22) == table('../unit_pairs/pairs.txt')

for k in range(4, 256):
    m = (k*k).bit_length()-1
    target = 2**(m-1)
    legal = [(e, f, s) for _, e, f, s, l, r, *_ in patterns if l <= k <= r]
    w = {n+k: sum(a(n+j) << (k-j) for j in range(1, k+1))
         for n in range(k+3, 2*k+3)}
    exact = [(e, 0, 0) for e in w if w[e] % (2*target) == target]
    exact.extend((e, f, s) for e in w for f in w if e < f for s in (-1, 1)
                 if (w[e]+s*w[f]) % (2*target) == target)
    assert sorted(legal) == sorted(exact)

length, pos = gap(exists[4:])
print(f"{len(patterns)} patterns, {len(units)} units, {exists.sum()} covered depths")
print(f"Longest gap of {length} starts at {pos+4}. Complete search agrees through 255.")
