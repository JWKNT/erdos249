"""Validate all eligible counts, witnesses and minima via direct sums and floor sums."""
import csv
from array import array
from math import gcd, isqrt
from pathlib import Path

BITS = 112
Q = 1 << BITS
BOUND = 1 << 26


def floor_sum(n, m, a, b):
    """Sum floor((ai+b)/m) for 0 <= i < n via Euclidean recursion."""
    ans = 0
    while True:
        d, a = divmod(a, m)
        e, b = divmod(b, m)
        ans += n*(n-1)//2*d + n*e
        if a*n + b < m:
            return ans
        n, b = divmod(a*n+b, m)
        a, m = m, a


def exclude_smaller(x, y, j, F, cap):
    # Relax the inequality by more than the truncation error for all weights.
    x, y = j*x, j*y
    e = Q*F + 2*j*cap*BOUND
    assert x > e and y > 2*e
    top = min(cap, (cap*y+e)//x)
    n = (top+1)//2
    assert floor_sum(n, y, 2*x, x+e) == floor_sum(n, y, 2*x, x-e-1)


def sieve(n):
    p = bytearray(b'\1')*(n+1)
    p[:2] = b'\0\0'
    for k in range(2, isqrt(n)+1):
        if p[k]:
            p[k*k::k] = b'\0'*((n-k*k)//k+1)
    return p


def half(n):
    r = n
    d = 2
    while d*d <= n:
        if n % d == 0:
            r -= r//d
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        r -= r//n
    return r//2


def check(j, table, prime):
    X = 1 << j
    l, r = (246*X+99)//100, 251*X//100
    base, size = l-6, r+BITS+1-(l-6)
    values = array('I', range(base, base+size))
    rem = array('I', values)
    for d in range(2, isqrt(r+BITS)+1):
        if not prime[d]:
            continue
        for k in range(-base % d, size, d):
            values[k] -= values[k]//d
            while rem[k] % d == 0:
                rem[k] //= d
    for k, d in enumerate(rem):
        if d > 1:
            values[k] -= values[k]//d
        values[k] //= 2

    def a(t):
        return values[t-base]

    def tail(t):
        return sum(a(t+k) << (BITS-k) for k in range(1, BITS+1))

    def label(t):
        return sum(a(t-k) << k for k in range(m)) % F

    assert r+BITS+2 < 2*BOUND
    for m in range(1, 7):
        F, limit = 1 << m, 2*X >> m
        eligible = {'block': 0, 'label': 0}
        wins = set()
        lo = (l+F-1)//F
        for p in range(lo + (3-lo) % 8, r//F+1, 8):
            t = F*p
            if not prime[p]:
                continue
            if any(d**5 <= X and (p-1) % d == 0 for d in range(3, 35, 2)):
                continue
            if label(t-1):
                continue
            assert label(t) == F//2
            x, y = tail(t), tail(t-1)
            for kind in eligible:
                if kind == 'block' and any(a(t-k) % F for k in range(1, m+1)):
                    continue
                eligible[kind] += 1
                row = table[kind, j, m]
                h = int(row['height'])
                exclude_smaller(x, y, j, F, h-1 if h else limit)
                if t != int(row['t']):
                    continue
                A, B, K = (int(row[k]) for k in ('A', 'B', 'K'))
                assert 1 <= min(A, B) <= max(A, B) == h <= limit
                assert gcd(A, B) == A % 2 == 1
                assert (A*label(t)-B*label(t-1)) % F == F//2
                assert X <= K <= 21*X//20 and K+3 <= t-K-1 < t-K <= 2*K+2
                assert (A*half(t-K)-B*half(t-K-1)) % 2 == 1
                err = A*x-B*y
                assert j*(abs(err)+(A+B)*BOUND) < Q*F
                assert abs(float(row['error'])-err/Q) < 1e-8
                wins.add(kind)
        for kind in eligible:
            row = table[kind, j, m]
            assert eligible[kind] == int(row['eligible'])
            assert (kind in wins) == (int(row['height']) != 0)


with Path(__file__).with_name('scan.tsv').open() as f:
    table = {(r['sample'], int(r['j']), int(r['m'])): r
             for r in csv.DictReader(f, delimiter='\t')}
assert len(table) == 180
prime = sieve(43_000_000)
for j in range(11, 26):
    check(j, table, prime)
print('All 180 rows verified by direct sums and floor sums.')
