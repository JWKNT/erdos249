"""Independent checks for gap_scan.tsv using integer sums and trial division."""
from collections import Counter
from csv import DictReader
from functools import cache
from math import ceil, isqrt, log, log2
from pathlib import Path


@cache
def phi(n):
    value = n
    for p in range(2, isqrt(n) + 1):
        if p*p > n:
            break
        if n % p == 0:
            value -= value//p
            while n % p == 0:
                n //= p
    if n != 1:
        value -= value//n
    return value


def check(row, j, high):
    x, m, h, step, total, matched, best, gap, e, f, k = map(int, row.values())
    assert x == 2**j and h**4 <= x**3 < (h+1)**4
    B = log(log(x))
    assert m == (ceil(log2(x*B))+1 if high else ceil(log2(x*log(B)/B)))
    products = [1]
    for p in range(2, 50):
        if phi(p) == p-1:
            products.append(products[-1]*p)
            if products[-1] > h:
                break
    assert step == max(v for v in products if v**3 <= x)
    assert total >= matched >= 0 and (matched > 0) == (best >= step)
    assert gap == f-e and best == max(v for v in products if gap % v == 0)
    start = 5*x//2 + m
    assert start <= e < f < start+h and 10*f <= 27*x
    assert x <= k <= 21*x//20
    p, n = e-k, f-k
    assert k+3 <= p < n <= 2*k+2
    assert p % 4 == 3 and phi(p) == p-1 and phi(n) % 4 == 0
    mod, middle = 2**m, 2**(m-1)

    def label(a):
        return sum((phi(a-v)//2) << v for v in range(m)) % mod

    assert (label(e)-label(f)) % mod == middle
    if j <= 20:
        # One pass in endpoint order, without sorting by the label.
        seen = Counter()
        residues = Counter()
        all_count = step_count = 0
        for i in range(start, start+h):
            u = label(i)
            all_count += seen[u ^ middle]
            step_count += residues[u ^ middle, i % step]
            seen[u] += 1
            residues[u, i % step] += 1
        assert (total, matched) == (all_count, step_count)


with Path(__file__).with_name("gap_scan.tsv").open() as f:
    rows = list(DictReader(f, delimiter="\t"))
assert len(rows) == 44
for idx, row in enumerate(rows):
    check(row, 11 + idx//2, idx % 2)
print("All 44 witnesses verified. Full pair counts agree for both moduli through X=2^20.")
