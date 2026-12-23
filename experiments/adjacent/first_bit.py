"""Exact two-position coverage at the first bit in frequent-midpoints.md."""
from math import ceil, log, log2


def bitmap(bits):
    buf = bytearray((len(bits) + 7) // 8)
    for i, flag in enumerate(bits):
        if flag:
            buf[i // 8] |= 1 << (i % 8)
    return int.from_bytes(buf, "little")


def test(x, phi):
    r = ceil(log2(x * log(log(x))))
    half = 1 << r
    low, high = (24*x + 9)//10, 27*x//10
    length = x//20 + 1
    # Bit k of a mask shifted by (high-e) tests current position e-x-k.
    interval = range(high-x, low-x-length, -1)
    marked = bitmap([n % 4 == 3 and phi[n] == n-1 for n in interval])
    even = bitmap([phi[n] % 4 == 0 for n in interval])
    pairs = []
    by_label = {}
    label = 0
    for e in range(low-r, high+1):
        label = (2*label + phi[e]//2) & (2*half-1)
        if e >= low:
            for f in by_label.get(label ^ half, ()):
                pairs.append((e-f, f, e))
            by_label.setdefault(label, []).append(e)
    mask = (1 << length) - 1
    worst = "-"
    covered = 0
    for gap, f, e in sorted(pairs):
        i, j = high-f, high-e
        hits = ((marked >> i) & (even >> j)) | ((marked >> j) & (even >> i))
        covered |= hits & mask
        if covered == mask:
            worst = gap
            break
    if x <= 4096:
        # Independent enumeration using the full truncated sum at each endpoint.
        labels = {e: sum((phi[e-j]//2) << j for j in range(r+1)) % (2*half)
                  for e in range(low, high+1)}
        gaps = []
        for k in range(x, x+length):
            candidates = [abs(e-f) for e in labels
                          if (e-k) % 4 == 3 and phi[e-k] == e-k-1
                          for f in labels if phi[f-k] % 4 == 0
                          and (labels[e]-labels[f]) % (2*half) == half]
            assert bool(candidates) == bool(covered & (1 << (k-x)))
            if candidates:
                gaps.append(min(candidates))
        assert worst == (max(gaps) if len(gaps) == length else "-")
    print(x, r+1, length, len(pairs), covered.bit_count(), worst, sep="\t")


if __name__ == "__main__":
    from array import array
    limit = 27*(1 << 20)//10
    phi = array("I", range(limit+1))
    for p in range(2, limit+1):
        if phi[p] == p:
            for n in range(p, limit+1, p):
                phi[n] -= phi[n] // p
    print("X", "m", "depths", "pairs", "covered", "worst_gap", sep="\t")
    for j in range(10, 21):
        test(1 << j, phi)
