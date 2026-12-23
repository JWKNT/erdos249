"""Audit the positive and negative scans, and produce an all-positive certificate."""
import csv
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).parent


def direct_totient(n):
    return sum(gcd(n, j) == 1 for j in range(1, n+1))


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def brute(k):
    m = 2 * (k.bit_length()-1)
    M = 1 << m
    phi = [direct_totient(n) for n in range(3*k+3)]
    def label(n):
        return sum((phi[k+n-j] // 2) << j for j in range(m)) % M
    positions = range(k+3, 2*k+3)
    anchor = [label(n) for n in positions if n % 4 == 3 and prime(n)]
    even = [label(n) for n in positions if phi[n] % 4 == 0]
    for sign in (1, -1):
        two = {(x+sign*y) % M for x in anchor for y in even}
        three = set()
        for tried, x in enumerate(anchor, 1):
            three.update((x+sign*(a+b)) % M for a, b in combinations(even, 2))
            if len(three) == M:
                break
        bits = max(i for i in range(m+1)
                   if len({t % (1 << i) for t in three}) == 1 << i)
        yield [k, m, len(anchor), len(even), "plus" if sign == 1 else "minus",
               len(two), len(three), tried, bits]


def audit():
    with (HERE / "fixed_signs.tsv").open() as f:
        rows = list(csv.reader(f, delimiter="\t"))[1:]
    assert len(rows) == 24
    for i in range(4, 16):
        k = 1 << i
        pair = rows[2*(i-4):2*(i-3)]
        for s, row in zip(("plus", "minus"), pair):
            assert int(row[0]) == k and row[4] == s and int(row[1]) == 2*i
            assert int(row[5]) <= int(row[2])*int(row[3]) < k*k
            assert (int(row[6]) == k*k) == (int(row[8]) == 2*i) == (k >= 1024)
        if k <= 512:
            assert pair == [list(map(str, data)) for data in brute(k)]


def certificate(k):
    m = 2 * (k.bit_length()-1)
    phi = list(range(3*k+3))
    for p in range(2, len(phi)):
        if phi[p] == p:
            for n in range(p, len(phi), p):
                phi[n] -= phi[n] // p
    positions = range(k+3, 2*k+3)
    even = [n for n in positions if phi[n] % 4 == 0]
    W = {n: sum((phi[k+n-j] // 2) << j for j in range(m))
         for n in positions}
    maps = {}
    for p in positions:
        if p % 4 != 3 or not prime(p):
            continue
        rows = []
        for l in range(m, 0, -1):
            mask = (1 << l)-1
            target = 1 << (l-1)
            if l not in maps:
                first = {}
                for n in even:
                    first.setdefault(W[n] & mask, n)
                maps[l] = first
            for n in even:
                b = maps[l].get((target-W[p]-W[n]) & mask)
                if b is not None and b < n:
                    assert (W[p]+W[n]+W[b]) & mask == target
                    rows.append((k, l, p, b, n))
                    break
            else:
                break
        if len(rows) == m:
            return rows[::-1]
    raise ValueError("no common all-positive prime anchor")


def factor_totient(n):
    v = n
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            v -= v // p
            while n % p == 0:
                n //= p
    return v - v // n if n > 1 else v


def verify(rows):
    k, _, p, _, _ = rows[0]
    assert prime(p) and p % 4 == 3
    assert [l for _, l, *_ in rows] == list(range(1, (k*k).bit_length()))
    for K, m, P, a, b in rows:
        assert K == k and P == p and a < b and p not in (a,b)
        assert all(k+3 <= n <= 2*k+2 for n in (p,a,b))
        assert all(factor_totient(n) % 4 == 0 for n in (a,b))
        t = sum((factor_totient(k+n-j)//2) << j
                for n in (p,a,b) for j in range(m))
        assert t % (1 << m) == 1 << (m-1)


if __name__ == "__main__":
    audit()
    rows = certificate(32768)
    verify(rows)
    with (HERE / "positive.tsv").open("w") as f:
        print("K", "m", "prime", "a", "b", sep="\t", file=f)
        for record in rows:
            print(*record, sep="\t", file=f)
    print("Exhaustive checks through 512 passed. Verified", len(rows),
          "all-positive witnesses with common prime", rows[0][2])
