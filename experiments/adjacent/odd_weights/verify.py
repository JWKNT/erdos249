"""Independent checks of scan.tsv, using trial division and direct integer sums."""

import csv
import math
from functools import cache
from pathlib import Path

J = 112
Q = 1 << J
BOUND = 1 << 26  # s_{i+J} <= (i+J+2)/2 for the tested i


@cache
def phi(n):
    t = n
    p = 2
    while p*p <= n:
        if n % p == 0:
            t -= t//p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        t -= t//n
    return t


def a(n):
    return phi(n)//2


@cache
def direct(i):
    assert i + J + 2 < 2*BOUND
    label = sum(a(i-r) << r for r in range(64))
    tail = sum(a(i+r) << (J-r) for r in range(1, J+1))
    return label, tail


def visit(i):
    left, right = direct(i), direct(i+1)
    s, t = (i, i+1) if left[1] < right[1] else (i+1, i)
    A, x = direct(s)
    B, y = direct(t)
    assert y-x > BOUND
    return A, B, x, y, s, t


def passes(A, B, x, y, n, m, j):
    assert (n*A-(n-2)*B) % (1 << m) == 1 << (m-1)
    res = abs(n*x-(n-2)*y)
    err = (2*n-2)*BOUND
    assert (res-err)*j > Q << m or (res+err)*j < Q << m
    return res*j < Q << m


def verify(row):
    j, n, s, t, m, K, hits, eligible, cap = (
        int(row[k]) for k in ('j', 'n', 'smaller_at', 'larger_at', 'm', 'K',
                              'hit_pairs', 'eligible', 'max_m'))
    X = 1 << j
    l, r = (12*X+4)//5, 27*X//10
    match = row['type'] == 'matched'
    assert 0 <= hits <= eligible <= r-l and bool(n) == bool(hits)
    if not match:
        assert eligible == r-l and cap == math.ceil(3*math.log(math.log(X)))+3
    if n:
        assert l <= min(s, t) < max(s, t) <= r and abs(s-t) == 1
        A, B, x, y, u, v = visit(min(s, t))
        assert (u, v) == (s, t) and n % 2 == 1 and n >= 3
        assert 1 <= m <= cap <= 60 and passes(A, B, x, y, n, m, j)
        if match:
            assert (A-B) % (1 << m) == 0 and (A & -A) == 1 << (m-2)
        else:
            assert n <= 255
        assert X <= K <= 21*X//20 and m <= K
        assert K+3 <= min(s, t)-K < max(s, t)-K <= 2*K+2
        assert (s-K) % 4 == 3 and phi(s-K) == s-K-1
        assert (n*a(s-K)-(n-2)*a(t-K)) % 2 == 1
        # Recompute W_K modulo 2^m, retaining exactly the last m terms.
        def W(w):
            return sum(a(w+h) << (K-h) for h in range(K-m+1, K+1))
        assert (n*W(s-K)-(n-2)*W(t-K)) % (1 << m) == 1 << (m-1)
        res = (n*x-(n-2)*y)/Q
        tolerance = math.ldexp(4*n, -54) + abs(res)*1e-10
        assert abs(float(row['residual'])-res) < tolerance
        assert abs(float(row['threshold_fraction'])-abs(res)*j/2**m) < tolerance*j/2**m
    else:
        assert s == t == m == K == 0
    if j > 14:
        return

    # Independently enumerate all pairs at the four smallest scales.
    best = None
    count = successes = max_m = 0
    for i in range(l, r):
        A, B, x, y, u, v = visit(i)
        if match:
            m0 = (A & -A).bit_length()+1
            assert m0 <= 64
            if (A-B) % (1 << m0):
                continue
            max_m = max(max_m, m0)
            # The real zero of 2*s_v-h*(s_v-s_u) is below h0+2.
            # Check odd heights until the first odd integer above that bound.
            h0 = 2*y//(y-x)
            assert (h0+2)*(y-x-BOUND) > 2*(y+BOUND)
            cand = range(3, h0+4, 2)
        else:
            cand = range(3, 256, 2)
        count += 1
        for h in cand:
            z = h*A-(h-2)*B
            bit = (z & -z).bit_length()
            if not match and not (0 < bit <= cap):
                continue
            if match:
                assert bit == m0
            if passes(A, B, x, y, h, bit, j):
                successes += 1
                if best is None or best[0] > h:
                    best = h, u, v, bit
                break
    assert (count, successes) == (eligible, hits)
    assert (best or (0, 0, 0, 0)) == (n, s, t, m)
    if match:
        assert max_m == cap


with Path(__file__).with_name('scan.tsv').open() as f:
    data = list(csv.DictReader(f, delimiter='\t'))
assert [(int(r['j']), r['type']) for r in data] == [
    (j, kind) for j in range(11, 26) for kind in ('matched', 'free')]
for row in data:
    verify(row)
print('Verified all reported witnesses, depths and independent j=11..14 scans.')
