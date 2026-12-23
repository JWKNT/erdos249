"""Nearest even partner for every prescribed prime at every tested depth.

Run python3 -B prescribed.py > prescribed.tsv. Python 3.10+.
"""
from bisect import bisect_left
from collections import Counter
from math import ceil, log, log2
from sys import argv

from bit_rank import totients


def bitmap(flags):
    buf = bytearray()
    for i, flag in enumerate(flags):
        if not (i & 7):
            buf.append(0)
        if flag:
            buf[-1] |= 1 << (i & 7)
    return int.from_bytes(buf, "little")


def halves(x):
    return 1 << ceil(log2(x * log(log(x))))


def parameters(x):
    return (24*x + 9)//10, 27*x//10, x//20+1


def distances(rows, target, modulus):
    """Increasing circular distance. Each index is consumed just once."""
    right = bisect_left(rows, (target, 0))
    left = right - 1
    n = len(rows)
    while right - left <= n:
        a, i = rows[left % n]
        b, j = rows[right % n]
        dl, dr = (target - a) % modulus, (b - target) % modulus
        if dl < dr:
            yield dl, i
            left -= 1
        else:
            yield dr, j
            right += 1


def test(x, phi):
    lo, hi, count = parameters(x)
    half = halves(x)
    mod = half*2
    # At endpoint e the bit at hi-e+k marks the current position e-x-k.
    domain = range(hi-x, lo-x-count, -1)
    anchor = bitmap(n % 4 == 3 and phi[n] == n-1 for n in domain)
    even = bitmap(phi[n] % 4 == 0 for n in domain)
    mask = (1 << count) - 1
    a = 0
    rows = []
    for i in range(lo-half.bit_length()+1, hi+1):
        a = (2*a + phi[i]//2) % mod
        if i >= lo:
            rows.append((a, i))
    rows.sort()
    errors = Counter()
    worst = (-1, 0, 0, 0)
    for word, e in rows:
        if not 255*x <= 100*e <= 265*x:
            continue
        remaining = (anchor >> (hi-e)) & mask
        if not remaining:
            continue
        for err, j in distances(rows, word ^ half, mod):
            covered = remaining & (even >> (hi-j))
            if not covered:
                continue
            assert e != j
            errors[err] += covered.bit_count()
            if err > worst[0]:
                k = x + (covered & -covered).bit_length()-1
                worst = (err, k, e-k, j-k)
            remaining ^= covered
            if not remaining:
                break
        assert not remaining
    return errors, worst


def direct(x, phi):
    """Reference loop over all (K,p,n) with labels from the defining sum."""
    lo, hi, count = parameters(x)
    half = halves(x)
    mod = 2*half
    a = {e: sum((phi[e-j]//2) << j for j in range(half.bit_length())) % mod
         for e in range(lo, hi+1)}
    out = Counter()
    for k in range(x, x+count):
        options = [v for i, v in a.items() if phi[i-k] % 4 == 0]
        for i, w in a.items():
            p = i-k
            if 255*x <= 100*i <= 265*x and p % 4 == 3 and phi[p] == p-1:
                out[min(abs((w-v) % mod - half) for v in options)] += 1
    return out


def verify_worst(x, phi, result):
    err, k, p, n = result
    lo, hi, count = parameters(x)
    half = halves(x)
    mod = 2*half

    def label(i):
        return sum((phi[i-j]//2) << j for j in range(half.bit_length())) % mod

    assert x <= k < x+count and 255*x <= 100*(p+k) <= 265*x
    assert p % 4 == 3 and phi[p] == p-1
    assert lo <= n+k <= hi and phi[n] % 4 == 0 and p != n
    assert k+3 <= min(p, n) <= max(p, n) <= 2*k+2
    w = label(p+k)
    assert abs((w-label(n+k)) % mod - half) == err
    assert not any(abs((w-label(i)) % mod - half) < err
                   for i in range(lo, hi+1) if phi[i-k] % 4 == 0)


def percentile(hist, percent):
    cumulative = 0
    total = hist.total()
    for err, freq in sorted(hist.items()):
        cumulative += freq
        if cumulative * 100 >= percent * total:
            return err
    raise AssertionError("empty sample")


if __name__ == "__main__":
    last = int(argv[1]) if len(argv) > 1 else 20
    assert 10 <= last <= 23
    print("X", "m", "depths", "cases", "exact", "p50", "p99", "worst",
          "K", "p", "n", sep="\t", flush=True)
    phi = totients(27*(1 << last)//10)
    for j in range(10, last+1):
        x = 1 << j
        hist, worst = test(x, phi)
        if j <= 12:
            assert hist == direct(x, phi)
        verify_worst(x, phi, worst)
        print(x, halves(x).bit_length(), parameters(x)[2], hist.total(),
              hist[0], percentile(hist, 50), percentile(hist, 99),
              *worst, sep="\t", flush=True)
