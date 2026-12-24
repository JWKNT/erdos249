"""Reproduce the first three scales by divisor sums and divisors of each start."""
from collections import Counter, defaultdict
import csv
from math import isqrt
from pathlib import Path


def check(power):
    x = 1 << power
    lo, hi = (12*x + 4)//5, (27*x)//10
    k = (3*power)//8
    L = isqrt(isqrt(isqrt(x**3)))
    # Use sum_{d|n} phi(d) = n. Only the last k+8 terms matter.
    phi = list(range(hi + 1))
    for d in range(1, hi + 1):
        for n in range(2*d, hi + 1, d):
            phi[n] -= phi[d]
    divisors = defaultdict(list)
    for d in range(L, 2*L):
        for n in range(((lo+d-1)//d)*d, hi + 2, d):
            divisors[n].append(d)
    words = {n: sum((phi[n-i-1]//2) << i for i in range(k+8))
             for n in range(lo, hi+1)}
    for bits in (k, k+4, k+8):
        groups = defaultdict(list)
        histogram = Counter()
        for n, word in words.items():
            b = word % (1 << bits)
            histogram[b] += 1
            for u in divisors[n]:
                for w in divisors[n+1]:
                    groups[u, w].append(b)
        peaks = [max(Counter(g).values()) for g in groups.values()]
        count = sum(map(len, groups.values()))
        yield [x, L, bits, len(groups), count, sum(peaks), sum(m > 1 for m in peaks),
               count - len(groups),
               sum(a == b for g in groups.values() for a, b in zip(g, g[1:])),
               sum(c*(c-1) for c in histogram.values()), len(words)*(len(words)-1)]


if __name__ == "__main__":
    with Path(__file__).with_name("progressions.tsv").open() as f:
        table = csv.reader(f, delimiter="\t")
        next(table)
        for p in (12, 14, 16):
            for row in check(p):
                saved = list(map(int, next(table)))
                assert row == saved, (row, saved)
            print(f"X = {1 << p} verified at all three precisions")
