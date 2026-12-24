"""Independent full re-count by right neighbor, with trial division."""
import csv
from collections import defaultdict
from itertools import combinations
from math import isqrt
from pathlib import Path

MAX_J = 18
LIMIT = 2 << MAX_J
SMALL = [p for p in range(2, isqrt(LIMIT) + 1)
         if all(p % d for d in range(2, isqrt(p) + 1))]


def totient(n):
    value = n
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            value -= value // p
            while n % p == 0:
                n //= p
    if n > 1:
        value -= value // n
    return value


def scan(j, phi):
    x = 1 << j
    left, right = defaultdict(list), defaultdict(list)
    for n in range(x, 2 * x):
        left[phi[n - 1]].append(n)
        right[phi[n + 1]].append(n)
    left_pairs = rows = keys = repeated = matches = different = 0
    hits = []
    for r1 in sorted(right):
        buckets = defaultdict(list)
        for a in right[r1]:
            for b in left[phi[a - 1]]:
                left_pairs += a < b
                if phi[a] > phi[b] and phi[b + 1] != r1:
                    buckets[phi[b + 1], phi[a] - phi[b]].append((a, b))
                    rows += 1
        keys += len(buckets)
        for (r2, d), pairs in buckets.items():
            if len(pairs) == 1:
                continue
            repeated += 1
            for (a, b), (c, e) in combinations(pairs, 2):
                matches += 1
                if phi[a - 1] == phi[c - 1]:
                    continue
                different += 1
                if len({phi[a], phi[b], phi[c], phi[e]}) == 4:
                    raw = (r1, r2, d, a, b, c, e)
                    if phi[a - 1] > phi[c - 1]:
                        a, b, c, e = c, e, a, b
                    hits.append((raw, (j, a, b, c, e, phi[a - 1], phi[c - 1], r1, r2, d)))
    found = [row for _, row in sorted(hits)]
    example = found[0][1:5] if found else (0,) * 4
    return (j, left_pairs, rows, keys, repeated, matches, different, len(found), *example), found


def table(name):
    with Path(__file__).with_name(name).open() as f:
        rows = csv.reader(f, delimiter="\t")
        next(rows)
        return [tuple(map(int, row)) for row in rows]


if __name__ == "__main__":
    phi = [totient(n) for n in range(LIMIT + 1)]
    counts, hits = [], []
    for j in range(10, MAX_J + 1):
        summary, found = scan(j, phi)
        counts.append(summary)
        hits.extend(found)
    if counts != table("translate.tsv") or hits != table("translate-hits.tsv"):
        raise SystemExit("Translation count or witness mismatch")
    print(f"Verified {sum(row[2] for row in counts):,} rows and {len(hits)} hits.")
    for n in hits[0][1:5]:
        print(n, *phi[n - 1:n + 2])
