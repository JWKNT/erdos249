"""Summarize the scan and check fixed-anchor minima without the bucket algorithm."""
from collections import Counter
import csv
import hashlib
from itertools import groupby
from pathlib import Path
import sys


def direct(k, a, prime_only):
    d = (k*k).bit_length()-1
    mask = (1 << d)-1
    odds, evens = [], []
    for n in range(k+3, 2*k+3):
        w = sum(a[n+k-j] << j for j in range(d)) & mask
        if not a[n] % 2:
            evens.append(w)
        elif not prime_only or (n % 4 == 3 and all(n % j for j in range(2, int(n**.5)+1))):
            odds.append(w)
    pairs, unknown = 0, [mask]*len(odds)
    # Independent residue counts at each precision. For a signed first
    # even term y, delete both signs of its own column when seeking z.
    for m in range(1, d+1):
        half = 1 << (m-1)
        mod = 2*half
        count = Counter(x % mod for w in evens for x in (w, -w))
        count[0] += 1
        pair = False
        for i, anchor in enumerate(odds):
            target = (half-anchor) % mod
            if count[target]:
                pair = True
                unknown[i] -= half
            else:
                for w in evens:
                    if any(count[r] > (w % mod == r) + (-w % mod == r)
                           for r in ((target-w) % mod, (target+w) % mod)):
                        unknown[i] -= half
                        break
        if pair:
            pairs |= half
    prefix = shared = 0
    missing = mask
    for i, bad in enumerate(unknown, 1):
        missing &= bad
        if not prefix and not missing:
            prefix = i
        if not bad:
            shared = i
            break
    return k, d, len(odds), mask ^ pairs, missing, prefix, shared


def summarize(rows, key, prime_only):
    file = Path(__file__).with_name("prime-midpoints.tsv" if prime_only else "midpoints.tsv")
    with file.open("w") as f:
        print("d", "lo", "hi", "pairs", "triples", "shared", "first", "max_rank",
              "earliest_max", "max_prefix", sep="\t", file=f)
        for d, band in groupby(rows, key=lambda r: r[1]):
            group = list(band)
            largest = max(r[6] for r in group)
            print(d, group[0][0], group[-1][0], sum(not r[3] for r in group),
                  sum(not r[4] for r in group), sum(r[6] > 0 for r in group),
                  sum(r[6] == 1 for r in group), largest,
                  next(r[0] for r in group if r[6] == largest),
                  max(r[5] for r in group), sep="\t", file=f)
    print("Input SHA256", key)
    print("Depths with two terms sufficient", sum(not r[3] for r in rows))
    print("Depths missing a three-term representation", [r[0] for r in rows if r[4]])
    print("Shared rank, 0 means absent", sorted(Counter(r[6] for r in rows).items()))


if __name__ == "__main__":
    src = Path(sys.argv[1])
    prime_only = sys.argv[2:] == ["prime"]
    with src.open() as f:
        rows = [tuple(map(int, r.values())) for r in csv.DictReader(f, delimiter="\t")]
    assert [r[0] for r in rows] == list(range(4, 65537))
    for k, d, odd, bad2, bad3, prefix, rank in rows:
        assert d == (k*k).bit_length()-1 and 0 <= bad2 < 1 << d
        assert (bad3 & bad2) == bad3 and bool(bad3) == (prefix == 0)
        assert 0 <= prefix <= odd and (not rank or 1 <= prefix <= rank <= odd)
    # Trial division, separate from the C++ totient sieve.
    def halfphi(n):
        value, p = n, 2
        while p*p <= n:
            if n % p == 0:
                value -= value//p
                while n % p == 0:
                    n //= p
            p += 1
        if n > 1:
            value -= value//n
        return value//2

    checks = set(range(4, 129)) | {187, 255, 256, 401, 512, 1024}
    a = [halfphi(n) for n in range(3*max(checks)+3)]
    for k in sorted(checks):
        assert direct(k, a, prime_only) == rows[k-4], k
    print("Direct count checks passed at", len(checks), "depths.")
    summarize(rows, hashlib.sha256(src.read_bytes()).hexdigest(), prime_only)
