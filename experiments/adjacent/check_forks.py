"""Independent direct checks of the recorded prime pairs and the first six counts."""
from csv import DictReader
from math import ceil, log, log2
from pathlib import Path
from collections import Counter
from functools import lru_cache


@lru_cache(maxsize=None)
def phi(n):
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
    return result


def check(row):
    X, r, total, low, hits, matching, gap, p, q, K, F = map(int, row.values())
    assert r == 1 + int(log2(X*log(log(X))))
    M = 2**(r+1)
    left, right = ceil(24*X/10)-r, (27*X)//10-r

    def record(t):
        return sum((phi(t+u)//2) << (r-u) for u in range(1, r+1)) % M

    if X <= 32768:
        groups = [Counter(), Counter()]
        for t in range(left, right+1):
            if phi(t) == t-1:
                groups[t % 4 == 3][record(t)] += 1
        a, b = groups
        assert sum(a.values())+sum(b.values()) == total
        assert sum(a[k]*b[k] for k in a) == hits
        assert sum(min(a[k], b[k]) for k in a) == matching
        assert sum(a[k]*(b[k]+b[k ^ (M//2)]) for k in a) == low

    if not hits:
        assert not any((p, q, K, F, gap))
        return 0
    assert left <= p <= right and left <= q <= right
    assert (p % 4, q % 4, abs(p-q)) == (3, 1, gap)
    assert (phi(p), phi(q)) == (p-1, q-1)
    assert record(p) == record(q) == F
    assert X <= K <= (21*X)//20
    u, v = p+r-K, q+r-K
    assert K+3 <= min(u,v) < max(u,v) <= 2*K+2
    assert phi(u) == u-1 and u % 4 == 3 and phi(v) % 4 == 0
    diff = sum(((phi(K+u-i)-phi(K+v-i))//2) << i for i in range(r+1))
    assert diff % M == M//2
    return 1


with Path(__file__).with_name("prime_forks.tsv").open() as f:
    rows = list(DictReader(f, delimiter="\t"))
    assert [int(row["X"]) for row in rows] == [2**j for j in range(10,26)]
    print(sum(map(check, rows)), "prime-pair witnesses verified in", len(rows), "scales")
