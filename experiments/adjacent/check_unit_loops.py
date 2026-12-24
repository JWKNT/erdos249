"""Verify every saved cycle and extracted pair with fresh, local factorizations."""
import csv
from functools import lru_cache
from pathlib import Path

flags = bytearray([1])*4001
primes = []
for p in range(2, len(flags)):
    if flags[p]:
        primes.append(p)
        for v in range(p*p, len(flags), p):
            flags[v] = 0


@lru_cache(None)
def phi(n):
    assert 1 <= n < len(flags)**2
    ans = n
    for p in primes:
        if p*p > n:
            break
        if n % p == 0:
            ans -= ans//p
            while n % p == 0:
                n //= p
    return ans - ans//n if n > 1 else ans


def a(i):
    return phi(i)//2


def label(i, m):
    return sum(a(i-r) << r for r in range(m)) % (1 << m)


@lru_cache(None)
def future(i):
    # 2^128 s_i up to an omitted part bounded by (i+130)/2.
    return sum(a(i+r) << (128-r) for r in range(1, 129))


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def check(entry):
    entry = dict(entry)
    steps = [tuple(map(int, t.split(':'))) for t in entry.pop('loop').split(',')]
    j,k,R,rank,threshold,length,v,m,e,f,diff,K = map(int, entry.values())
    X = 1 << j
    lo,hi = (12*X+4)//5, 27*X//10
    assert 12 <= j <= 22 and length == len(steps)
    assert 1 <= rank < hi-lo+1+(R if 'links' in entry else 0)
    assert len({i for i, _ in steps}) == length
    defect = 0
    witnessed = False
    for (i,r),(h,_) in zip(steps, steps[1:]+steps[:1]):
        x,y = i-r,h-r
        assert 0 <= r <= R and lo <= x <= hi and lo <= y <= hi and x != y
        assert label(x,k) == label(y,k)
        gap = abs(future(x)-future(y))
        assert gap+max(x,y)+130 < (threshold+2) << 96
        if {x,y} == {e,f} and m+r <= v+1:
            witnessed = True
        defect += sum((a(x+t)-a(y+t)) << (r-t) for t in range(1,r+1))
    assert witnessed and valuation(defect) == v and v >= k
    assert 1 <= m <= v+1 <= K and m > k
    assert (label(e,m)-label(f,m)) % (1 << m) == 1 << (m-1)
    assert abs(future(f)-future(e))+f+130 < (diff+2) << 96
    assert X <= K <= 21*X//20 and K+3 <= e-K < f-K <= 2*K+2
    assert (e-K) % 4 == 3 and phi(e-K) == e-K-1
    assert (a(e-K)-a(f-K)) % 2
    return j,k,R


if __name__ == '__main__':
    with Path(__file__).with_name('unit_loops.tsv').open() as f:
        trials = [check(row) for row in csv.DictReader(f,delimiter='\t')]
    assert trials == [(j,k,r) for j in range(12,23)
                      for k in (0,j.bit_length()-1) for r in (1,4,j)]
    print(f'{len(trials)} cycles, nonzero defects, midpoints and odd depths verified.')
