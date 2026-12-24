"""Verify the bounded depth translation, using the 54-form certificate."""
from functools import lru_cache
from math import isqrt
import sys

from verify import h, k

# The first prime above the cutoff has at least twice as many available
# residues as the number of pairs, after removing the original forms.
cutoff = 3000
assert cutoff > 2 * (k + k * (k - 1) // 2)
last = 1 << 21
length = 1_499_999
assert length < last
prime = bytearray(b"\x01") * (last + 1)
prime[:2] = b"\0\0"
for p in range(2, isqrt(last) + 1):
    if prime[p]:
        prime[p*p::p] = bytes((last - p*p) // p + 1)
small = [p for p in range(3, cutoff + 1) if prime[p]]
medium = [p for p in range(cutoff + 1, last + 1)
          if prime[p] and len({x % p for x in h}) < k]
sys.setrecursionlimit(max(sys.getrecursionlimit(), 4 * len(small) + 100))


@lru_cache(maxsize=None)
def bounds(i, n):
    """Bounds after forbidding one arbitrary residue at each of i primes."""
    if i == 0 or n == 0:
        return n, n
    lo, hi = bounds(i - 1, n)
    q, r = divmod(n, small[i - 1])
    # The forbidden progression has q or q+1 terms. Earlier restrictions
    # still exclude just one residue per prime in the progression index.
    return (max(0, lo - bounds(i - 1, q + bool(r))[1]),
            hi - bounds(i - 1, q)[0])


start = bounds(len(small), length)[0]
cost = sum(bounds(len(small), (length + p - 1) // p)[1] for p in medium)
# F divides the primorial through k times the product of all gaps.
assert h[-1].bit_length() * k * (k - 1) // 2 + k * k.bit_length() < 1_100_000
tail = 1_100_000 // 21
print("small-prime lower bound", start)
print("additional primes tested", len(medium), "loss at most", cost)
print("loss for primes above 2^21 at most", tail)
print("guaranteed survivors", start - cost - tail)
assert start > cost + tail
assert 4 * length + 1 <= 6_000_000
