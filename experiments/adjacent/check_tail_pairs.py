"""Direct checks of the reported witnesses and small-scale minima."""
from collections import defaultdict
from csv import DictReader
from functools import cache
from math import isqrt
from pathlib import Path


@cache
def phi(n):
    x = n
    for p in range(2, isqrt(x)+1):
        if p*p > n:
            break
        if n % p == 0:
            x -= x//p
            while n % p == 0:
                n //= p
    if n != 1:
        x -= x//n
    return x


def label(n, m):
    return sum((phi(n-v)//2) << v for v in range(m)) % (1 << m)


def tail(n):
    # Work in units of 2^-96. Even the full infinite tail to the
    # right of this sum adds less than 2^33 of these units.
    value = sum((phi(n+u)//2) << (96-u) for u in range(1, 97))
    assert (value >> 66) == ((value+2**33) >> 66)
    return value >> 66


def small_check(base, h, step, m):
    buckets = defaultdict(list)
    for n in range(base, base+h):
        top, low = divmod(label(n, m), 2**(m-1))
        buckets[n % step, low].append((top, tail(n)))
    return min(abs(a-b) for bucket in buckets.values()
               for i, (bit, a) in enumerate(bucket)
               for v, b in bucket[:i] if bit != v)


with Path(__file__).with_name("tail_pairs.tsv").open() as f:
    rows = list(DictReader(f, delimiter="\t"))
assert len(rows) == 57
for idx, row in enumerate(rows):
    x, h, step, m, delta, e, f, k = map(int, row.values())
    j = 14 + idx//3
    assert x == 2**j and h**4 <= x**3 < (h+1)**4
    assert m == (1, j//2, j-isqrt(j))[idx % 3]
    product = 1
    for p in range(2, 50):
        if phi(p) == p-1:
            if (product*p)**3 > x:
                break
            product *= p
    assert step == product and (f-e) % step == 0
    base = 5*x//2
    assert base <= e < f < base+h <= 27*x//10
    assert x <= k <= 21*x//20
    p, n = e-k, f-k
    assert k+3 <= p < n <= 2*k+2
    assert p % 4 == 3 and phi(p) == p-1 and phi(n) % 4 == 0
    assert (label(e, m)-label(f, m)) % (2**m) == 2**(m-1)
    assert delta == abs(tail(e)-tail(f))
    if j <= 18:
        assert delta == small_check(base, h, step, m)

print("All 57 exact midpoints, tail bounds and current parities verified.")
print("Independent exhaustive minima agree through X=2^18.")
