"""Check consecutive scan witnesses and independently search all 4<=K<=20.

Usage: python3 -B check.py
The C++ searches certify larger-K minimality by exhausting lower supports.
"""
from collections import Counter
from functools import lru_cache
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LIMITS = (2048, 1024, 256)

@lru_cache(None)
def a(n):
    return sum(gcd(i, n) == 1 for i in range(1,n+1)) // 2

def row(k, n):
    w = sum(a(n+j) << (k-j) for j in range(1,k+1))
    return a(n), a(n+1), a(n+2), w

def all_sums(columns, m):
    """Minimum support per sum, trying 0, +, - at every individual position."""
    def generate(j, s, count):
        if j == len(columns):
            yield s, count
            return
        col = columns[j]
        yield from generate(j+1, s, count)
        for c in (1,-1):
            t = tuple(x+c*y for x,y in zip(s,col))
            yield from generate(j+1, t[:-1]+(t[-1]%m,), count+1)
    best = {}
    for s,count in generate(0, (0,)*len(columns[0]), 0):
        if count < best.get(s, 100):
            best[s] = count
    return best

def exhaustive(k,d,m):
    # Fixed halves of the *index interval*, unlike the C++ split by support.
    cols = []
    for n in range(k+3, 2*k+3):
        v = row(k,n)
        cols.append(v[:d+1]+(v[-1],))
    lo = all_sums(cols[:k//2], m)
    hi = all_sums(cols[k//2:], m)
    best = k+1
    for s,count in lo.items():
        need = ((1-s[0],)+tuple(-x for x in s[1:-1])+((m//2-s[-1])%m,))
        if need in hi:
            best = min(best, count+hi[need])
    return best if best<=k else None

def load(d,limit):
    rows = {}
    for line in (ROOT / f'results{d}.txt').read_text().splitlines():
        k,shift,m,result,*entries = line.split()
        k,shift,m = map(int,(k,shift,m))
        assert shift == d and k not in rows
        assert m > 0 and not (m & (m-1)) and m<=k*k<2*m
        terms = list(map(int,entries))
        if result == 'none':
            assert not terms and k<=20
            minimum = None
        else:
            minimum = int(result)
            assert len(terms) == len(set(map(abs,terms))) == minimum
            assert all(k+3<=abs(n)<=2*k+2 for n in terms)
            vals = [row(k,abs(n)) for n in terms]
            sums = [sum(t if n>0 else -t for t,n in zip(col,terms))
                    for col in zip(*vals)]
            assert sums[:d+1] == [1]+[0]*d and sums[-1]%m == m//2, (k,d)
        if k <= 20:
            assert exhaustive(k,d,m) == minimum, (k,d)
        rows[k] = minimum
    assert list(rows) == list(range(4,limit+1))
    return rows

def report(d, rows):
    def counts(lo, hi):
        part = [rows[k] for k in range(lo,hi+1)]
        bins = Counter('none' if b is None else
                       'below' if b<d+4 else
                       'equal' if b==d+4 else 'above' for b in part)
        return f'{d} {lo} {hi} ' + ' '.join(str(bins[s]) for s in ('below','equal','above','none'))
    print(counts(4,max(rows)))
    # Complete [2^a, 2^(a+1)) bins and the last singleton.
    lo = 4
    while lo <= max(rows):
        print(counts(lo,min(2*lo-1,max(rows))))
        lo *= 2
    print('support:count', ' '.join(f'{s if s is not None else "none"}:{n}' for s,n in sorted(
        Counter(rows.values()).items(),key=lambda u: u[0] or 0)))
    print('K with no solution', *(k for k,s in rows.items() if s is None))
    print('K with minimum > d+4', *(k for k,s in rows.items() if s and s>d+4))
    start = 1+max(k for k,s in rows.items() if s is None or s>d+4)
    print('Final range meeting d+4:', start, max(rows))
    print('Number meeting d+4 strictly there:', sum(s<d+4 for k,s in rows.items() if k>=start))
    return start

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('run without -O to enable checks')
    print('d first_K last_K below equal above none')
    data = [load(d,limit) for d,limit in enumerate(LIMITS)]
    start = max(report(d,rows) for d,rows in enumerate(data))
    joint = Counter(tuple(rows[k] for rows in data) for k in range(start,min(LIMITS)+1))
    print('Joint minima on', start, 'through', min(LIMITS))
    for triple,count in sorted(joint.items()):
        assert tuple(sorted(triple)) == triple
        print(*triple, count)
