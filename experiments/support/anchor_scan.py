"""Audit the prime-anchor scan and compare pair counts with the low-bit model."""
from collections import Counter
from itertools import groupby, combinations
from pathlib import Path
from hashlib import sha256
import math
import sys


def half_phi(n):
    result = n
    for p in range(2, math.isqrt(n)+1):
        if n % p == 0:
            result -= result//p
            while n % p == 0:
                n //= p
    if n > 1:
        result -= result//n
    return result//2


def analyze(k, rows, a, out):
    d = (k*k).bit_length()-1
    M = 1 << d
    labels = {n: sum(a[n+k-j] << j for j in range(d)) % M
              for n in range(k+3, 2*k+3)}
    even = [w for n, w in labels.items() if a[n] % 2 == 0]
    anchors = [n for n in labels if n % 4 == 3 and a[n] == (n-1)//2]
    assert anchors == [row[1] for row in rows]

    # Compute all counts for signed sums of up to two even positions modulo 64.
    f = Counter(sign*w % 64 for w in even for sign in (-1, 1))
    base = Counter({0: 1})
    base.update(f)
    for i, fi in f.items():
        for j, fj in f.items():
            # For each sign of one position, its two forbidden partners
            # have residues i and -i. Half the ordered pairs are needed.
            base[(i+j) % 64] += fi*(fj-(j == i)-(j == -i % 64))/2
    assert sum(base.values()) == 1+2*len(even)**2
    if k <= 512:
        # Independent exhaustive count including all sign choices.
        full = Counter({0: 1})
        full.update(sign*w % M for w in even for sign in (-1, 1))
        full.update((s*x+t*y) % M for x, y in combinations(even, 2)
                    for s in (-1, 1) for t in (-1, 1))
        assert all(sum(v for z, v in full.items() if z % 64 == r) == base[r]
                   for r in range(64))
        quotients = [{z % (1 << m) for z in full} for m in range(1, d+1)]
    groups = {}
    for _, p, low, v, hits, missing in rows:
        x = labels[p]
        assert low == x % 64 and v == ((x & -x).bit_length()-1 if x else d)
        assert (hits == 0) == bool(missing & (M//2))
        if k <= 512:
            assert hits == full[(M//2-x) % M]
            assert missing == sum(1 << i for i, q in enumerate(quotients)
                                  if ((1 << i)-x) % (2 << i) not in q)
        group = groups.setdefault(min(v, 5), [0]*6)
        mean = base[-low % 64]*64/M
        for j, val in enumerate((1, hits, mean, hits == 0, math.exp(-mean), not missing)):
            group[j] += val
    for v, (n, hits, expected, misses, poisson, all_m) in sorted(groups.items()):
        print(k, v if v < 5 else "5+", n, hits, f"{expected:.5f}", misses,
              f"{poisson:.5f}", all_m, sep="\t", file=out)


if __name__ == "__main__":
    src = Path(sys.argv[1])
    with src.open() as f:
        assert next(f).strip().split() == ["K", "anchor", "low6", "v2", "top_hits", "missing"]
        data = [tuple(map(int, line.split())) for line in f]
    assert sorted(set(r[0] for r in data)) == [1 << t for t in range(7, 18)]
    a = [half_phi(n) for n in range(3*(1 << 17)+3)]
    with Path(__file__).with_name("anchor_scan.tsv").open("w") as out:
        print("K", "v2", "anchors", "top_hits", "mean_total", "top_misses",
              "poisson_misses", "all_bits", sep="\t", file=out)
        for k, group in groupby(data, key=lambda r: r[0]):
            analyze(k, list(group), a, out)
    print("Checked", len(data), "anchors and exhaustive signed counts through 512.")
    print("Input SHA256", sha256(src.read_bytes()).hexdigest())
