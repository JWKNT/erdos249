"""Integer lower bounds used in §1 of first.md. Run python3 primorial.py."""

from math import isqrt

limit = 8_000_000
prime = bytearray(b'\x01') * (limit + 1)
for p in range(2, isqrt(limit) + 1):
    if prime[p]:
        prime[p*p::p] = bytes(1 + (limit - p*p) // p)

# For q odd and prime up to the current cutoff, the product of q is
# at least 10**exponent, the product of (1-1/q) at least lower/10**15.
exponent, lower = 0, 10**15
for q in range(3, limit + 1):
    if prime[q]:
        exponent += len(str(q)) - 1
        lower = lower * (q - 1) // q
    if q in (2000, 10_000, limit):
        print(q, exponent, lower)
