"""Verify last-bit equations for S and count disjoint violations.

Run python3 -B bit_rank.py > bit_rank.tsv with Python 3.10+.
"""
from collections import Counter
from math import ceil, comb, log, log2


def totients(limit):
    phi = list(range(limit + 1))
    for p in range(2, limit + 1):
        if phi[p] == p:
            for j in range(p, limit + 1, p):
                phi[j] -= phi[j] // p
    return phi


def bits(phi, lo, hi):
    # For T_j = sum_{v>=1} phi(j+v) / 2^v, propagate integer
    # bounds on floor(T_j) back from the cutoff, using T_j <= j+2.
    end = hi + 80
    lower, upper = 0, end + 2
    out = bytearray(hi - lo + 1)
    for j in range(end, lo, -1):
        lower = (phi[j] + lower) // 2
        upper = (phi[j] + upper) // 2
        if j - 1 <= hi:
            assert lower == upper, (j, lower, upper)
            out[j - 1 - lo] = lower & 1
    return out


def counts(hist):
    sizes = Counter(a + b for a, b in hist.values())
    n = sum(k * v for k, v in sizes.items())
    pairs = sum(k * (k - 1) // 2 * v for k, v in sizes.items())
    violations = sum(a * b for a, b in hist.values())
    disjoint = sum(min(a, b) for a, b in hist.values())
    expected = sum(v * (k / 2 - k * comb(k - 1, (k - 1) // 2) / 2**k)
                   for k, v in sizes.items())
    return n, len(hist), n - len(hist), pairs, violations, disjoint, f"{expected:.3f}"


def check(phi, x):
    lo, hi = (12 * x + 4) // 5, (27 * x) // 10
    r = ceil(log2(x * log(log(x))))
    R = 1 << r
    assert hi + 2 < R
    digit = bits(phi, lo - r - 1, hi - r)
    all_records, primes = {}, {}
    a = 0
    for i in range(lo - r, hi + 1):
        a = (2 * a + phi[i] // 2) % (2 * R)
        if i < lo:
            continue
        low = a % R
        e = int(low >= R // 2)
        u = digit[i - lo] ^ (e & digit[i - lo + 1])
        assert (u ^ e) == a // R, (x, i)
        all_records.setdefault(low, [0, 0])[u] += 1
        if phi[i - r] == i - r - 1:
            primes.setdefault(low, [0, 0])[u] += 1
    for name, hist in (("all", all_records), ("prime", primes)):
        print(x, r, name, *counts(hist), sep="\t")


if __name__ == "__main__":
    print("X", "r", "starts", "N", "classes", "rank", "pairs", "violations",
          "disjoint", "fair_disjoint", sep="\t")
    phi = totients((27 << 20) // 10 + 80)
    for j in range(11, 21):
        check(phi, 1 << j)
