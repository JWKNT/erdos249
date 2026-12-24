"""Verify return witnesses by trial division and 180 terms of each tail."""
import csv
import itertools
from functools import lru_cache
from pathlib import Path

@lru_cache(None)
def phi(n):
    result = n
    p = 2
    while p*p <= n:
        if n % p == 0:
            result -= result//p
            while n % p == 0:
                n //= p
        p += 1
    return result - result//n if n > 1 else result

def level(n, v):
    x = sum((phi(n-i)//2-phi(v-i)//2) << i for i in range(64))
    assert x % (1 << 64)
    return (x & -x).bit_length()

def error(n, v, m):
    # 180 terms, then a rigorous bound using s_i <= (i+2)/2.
    x = 0
    for i in range(1, 181):
        x = 2*x + phi(n+i)//2-phi(v+i)//2
    rem = n+182
    return tuple(max(0, 2*abs(x)+t) << (64-m) for t in (-rem, rem))


def check(row):
    j, mode, n, v, k, g = [row[h] for h in ('j','mode','n','v','K','g')]
    assert 2**j <= v < n < 2**(j+1) and 5*n <= 7*v
    assert n//3+6 <= k and 2*k+6 <= v
    assert k+5 <= v-1-k < n-1-k <= 2*(k-8)+2
    assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
    d = phi(n)-phi(v)
    assert d and phi(n+1)-phi(v+1) == -2*d
    m, u, final = [level(n+i,v+i) for i in (-1,0,1)]
    assert (m,u,final) == (row['M_before'],row['M_middle'],m+2)
    assert (u < m) == (mode != 0)
    if mode == 3:
        assert g == next(i for i in range(1,9) if phi(n-i) == phi(v-i))
    alpha, beta = error(n-1,v-1,m)
    if mode == 2:
        mid = error(n,v,u)
        alpha, beta = max(alpha,mid[0]),max(beta,mid[1])
    assert row['lo100']<<145 <= alpha <= beta <= row['hi100']<<145
    assert row['hi100'] < row['other100']

with Path(__file__).with_name('scan.tsv').open() as f:
    rows = [{k:int(v) for k,v in r.items()} for r in csv.DictReader(f,delimiter='\t')]
assert [(r['j'],r['mode']) for r in rows] == list(itertools.product(range(9,22),range(4)))
for row in rows:
    check(row)
print('Verified', len(rows), 'witnesses.')
for key in ('constant','returns','drops','prior','adjacent','under16','under1024'):
    print(key, sum(r[key] for r in rows[::4]))
for mode in range(4):
    best = min(rows[mode::4],key=lambda r:r['hi100'])
    print(mode, *(best[k] for k in ('n','v','K','g','M_before','M_middle')), best['hi100']/2**100)

n, v = 38068, 37396
assert [level(n+i,v+i) for i in range(-5,2)] == [2,3,4,6,13,4,15]
assert [(phi(n+i)-phi(v+i))//2 for i in range(-4,2)] == [0,-3840,144,2752,-168,336]
assert phi(n-4) == phi(v-4) == 11520
assert error(821538,590651,4)[0] > 9733 << 245


# A new depth for an existing return, legal over the entire extended range.
n, v, k = 51246, 47202, 18039
offsets = [-1431, -831, 390, 879, 947, 989, 1040, 1326, 1482, 1752, 2045, 2916]
assert [level(n+i,v+i) for i in (-1,0,1)] == [20,2,22]
assert [(phi(n+i)-phi(v+i))//2 for i in (0,1)] == [-90,180]
assert error(n-1,v-1,20)[1]*10**6 < 293 << 245
assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
assert k+1+max(offsets)+3 <= v-1-k < n-1-k <= 2*(k+min(offsets))+2
for i in offsets:
    assert phi(n+i) == phi(v+i)
    assert level(n+i,v+i) == 1 + level(n+i-1,v+i-1) <= k+i
print('Verified 12 equal-totient offsets on the same two positions.')
