"""Independent exact check of spacing.tsv at the six smallest powers."""
from pathlib import Path
import csv
from itertools import combinations
from math import isqrt


def phi(n):
    v = n
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            v -= v // p
            while n % p == 0:
                n //= p
    return v if n == 1 else v-v//n


def check(k):
    m = (k*k).bit_length()-1
    candidates = [p for p in range(k+3, 2*k+3)
                  if p % 4 == 3 and all(p % i for i in range(2, isqrt(p)+1))]
    labels = {sum((phi(k+p-j)//2) << j for j in range(m)) % (k*k)
              for p in candidates}
    near = sum(min(abs(x-y), k*k-abs(x-y)) <= 2*k
               for x, y in combinations(labels, 2))
    peak = max(sum((y-x) % (k*k) <= 2*k for y in labels) for x in labels)
    return [k, len(candidates), len(labels), near, peak]


if __name__ == "__main__":
    with Path(__file__).with_name("spacing.tsv").open() as f:
        rows = [list(map(int, row)) for row in list(csv.reader(f, delimiter="\t"))[1:]]
    assert [r[0] for r in rows] == [1 << i for i in range(7, 24)]
    for row in rows[:6]:
        assert check(row[0]) == row
    assert all(r[1] == r[2] and r[4] <= 4 for r in rows)
    print("Independent checks through 4096 passed. All 17 rows have peak at most four.")
