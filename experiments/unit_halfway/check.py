"""Check every published witness and independently verify minima for K<=64."""
from itertools import combinations, product
from math import gcd
from pathlib import Path

def columns(k):
    a = [sum(gcd(t, n) == 1 for t in range(1, n+1)) // 2
         for n in range(3*k+3)]
    return {n: (a[n], a[n+1], a[n+2],
                sum(a[n+j] << (k-j) for j in range(1, k+1)) % (k*k))
            for n in range(k+3, 2*k+3)}

def total(y, col, d, mod):
    rows = [col[abs(v)] for v in y]
    coeffs = [1 if v > 0 else -1 for v in y]
    def dot(j):
        return sum(c*r[j] for c,r in zip(coeffs,rows))
    return tuple(dot(j) for j in range(d+1)) + (dot(-1) % mod,)

def sums(t, col, d, mod):
    for support in combinations(col, t):
        mask = sum(1 << j for j in support)
        for signs in product((1, -1), repeat=t):
            y = [c*j for c,j in zip(signs,support)]
            yield total(y,col,d,mod), mask

def possible(t, col, d, mod):
    seen = {}
    for value, mask in sums(t//2, col, d, mod):
        seen.setdefault(value, []).append(mask)
    for value, mask in sums(t-t//2, col, d, mod):
        target = ((1-value[0],) + tuple(-n for n in value[1:-1])
                  + ((mod//2-value[-1]) % mod,))
        if any(mask & u == 0 for u in seen.get(target, ())):
            return True
    return False

if __name__ == '__main__':
    cache = {}
    for line in Path(__file__).with_name('results.txt').read_text().splitlines():
        k,d,m,*y = map(int,line.split())
        if k not in cache:
            cache[k] = columns(k)
        col = cache[k]
        assert len(y) == len(set(map(abs,y))) == m
        assert total(y,col,d,k*k) == (1,)+(0,)*d+(k*k//2,)
        if k <= 64:
            for size in range(1,m):
                assert not possible(size,col,d,k*k), (k,d,size)
        print(k, d, m, 'minimum verified' if k <= 64 else 'witness verified')
