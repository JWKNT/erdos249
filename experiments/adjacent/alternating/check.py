"""Check the saved pairs by trial division, including all times on each pair."""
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
    n, v, k = (row[key] for key in ('n','v','K'))
    j = row['j']
    assert 2**j <= v < n < 2**(j+1) and 5*n <= 7*v and phi(n) == phi(v)
    assert n//3+1 <= k and 2*k+21 <= v
    assert phi(n-1-k)%4 == 2 and phi(v-1-k)%4 == 0
    m = [level(n+i,v+i) for i in range(17)]
    selected = tuple(row[key] for key in ('d1','t1','d2','t2'))
    assert tuple(m[i] for i in selected) == tuple(row['M_'+key] for key in ('d1','t1','d2','t2'))
    err = {i: error(n+i,v+i,m[i]) for i in range(1,17) if m[i] > m[i-1]+1}
    # Equal affine forms in the final tail difference imply identical scores.
    forms = {t:(16-t+m[t],sum((phi(n+i)//2-phi(v+i)//2) << (16-i)
                             for i in range(t+1,17))) for t in err}
    valid = {}
    for d,t,e,w in itertools.combinations(range(1,17),4):
        if t not in err or w not in err or m[d] >= m[d-1] or m[e] >= m[e-1]:
            continue
        if row['mode'] >= 1 and forms[t][1] == forms[w][1]:
            continue
        if row['mode'] == 2 and any(phi(n+i) <= phi(v+i) for i in range(1,w+1)):
            continue
        valid[d,t,e,w] = t if err[t] > err[w] else w
        assert forms[t] == forms[w] or max(err[t][0],err[w][0]) > min(err[t][1],err[w][1])
    peak = valid[selected]
    low, high = err[peak]
    assert all(forms[i] == forms[peak] or err[i][0] > high for i in valid.values())
    assert row['lo_100']<<145 <= low <= high <= row['hi_100']<<145
    assert row['hi_100'] < row['other_lo_100']

with Path(__file__).with_name('alt.tsv').open() as f:
    rows = [{k:int(v) for k,v in r.items()} for r in csv.DictReader(f,delimiter='\t')]
assert [(r['j'],r['mode']) for r in rows] == list(itertools.product(range(9,20),range(3)))
for row in rows:
    check(row)
print('Verified all 33 witnesses.')
