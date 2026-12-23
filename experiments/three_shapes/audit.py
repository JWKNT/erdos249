"""python3 -B audit.py   (standard library; reads bands.tsv, hits.tsv, units.tsv)"""
import csv
from functools import lru_cache
from math import gcd, isqrt
from collections import Counter


def load(path):
    with open(path, newline="") as f:
        return [tuple(map(int, row)) for row in list(csv.reader(f, delimiter="\t"))[1:]]


@lru_cache(None)
def a(n):
    # Trial division for independent verification of the three weighted columns.
    x, t, d = n, n, 2
    while d * d <= x:
        if x % d == 0:
            t -= t // d
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        t -= t // x
    assert t % 2 == 0
    return t // 2


def tail(e, m):
    return sum(a(e-j) << j for j in range(m)) % (1 << m)


bands, hits, units = (load(f"{f}.tsv") for f in ("bands","hits","units"))
X = bands[-1][2]
assert X & (X+1) == 0
prime = bytearray([1]) * (2*X+3)
prime[:2] = b"\0\0"
for p in range(2, isqrt(2*X+2)+1):
    if prime[p]:
        prime[p*p::p] = bytes(len(prime[p*p::p]))


def band(k):
    return (k*k).bit_length()-1


expected = []
for m,e,d,b,f,g,first,last,n,first_unit in hits:
    assert d > 0 and d % 2 == 0 and b in (3,-1)
    assert f == e + 2*d and g == e + d - b
    assert len({e,f,g}) == 3
    assert (tail(e,m)+tail(f,m)-tail(g,m)) % (1<<m) == 1<<(m-1)
    # Recompute every possible depth in the full band.
    depths = []
    left = isqrt((1<<m)-1)+1
    right = min(X, isqrt((2<<m)-1))
    for k in range(left,right+1):
        if not 2*k+3 <= min(e,f,g) or max(e,f,g) > 3*k+2:
            continue
        if (e-k) % 4 == 2:
            depths.append(k)
    assert (depths[0],depths[-1]) == (first,last)
    successes = []
    for k in depths:
        v, w = (e-k)//2, g-k
        if prime[v] and prime[v+d] and prime[w]:
            x,y = 2*v,2*(v+d)
            s = (b-1)//2
            assert s*(a(x)+a(y)-a(w)) == 1
            F1 = s*(a(x+1)+a(y+1)-a(w+1))
            expected.append((k,m,v,d,b,w,x,y,w,s,s,-s,F1))
            successes.append(k)
    assert (n,first_unit) == (len(successes),min(successes,default=0))
assert sorted(expected) == sorted(units)
assert len({(k,tuple(sorted((x,y,z)))) for k,m,v,d,b,w,x,y,z,*_ in units}) == len(units)
assert len({row[:4] for row in hits}) == len(hits)
next_k = 4
for m,lo,hi,*counts in bands:
    assert lo == next_k and lo <= hi and band(lo) == band(hi) == m
    assert lo == 4 or band(lo-1) != m
    next_k = hi+1
    patterns = [row for row in hits if row[0] == m]
    solutions = [row for row in units if row[1] == m]
    def split(rows, index):
        return [sum(row[index] == b for row in rows) for b in (3,-1)]
    assert counts == (split(patterns,3)
                      +split([row for row in patterns if row[8]],3)
                      +split(solutions,4)
                      +[len({row[0] for row in solutions if row[4] == b}) for b in (3,-1)]
                      +[len({row[0] for row in solutions}),0,sum(row[-1]==0 for row in solutions)])

# Full weighted integers and direct definition of phi, no recurrence or band search.
small = min(255,X)
data = [0,0,0]+[sum(gcd(i,n)==1 for i in range(1,n+1))//2 for n in range(3,3*small+3)]
P = [0,0]+[int(all(x%d for d in range(2,isqrt(x)+1))) for x in range(2,2*small+3)]
small_hits = set()
small_units = []
for k in range(4,small+1):
    m = band(k)
    W = {x: sum(data[x+j] << (k-j) for j in range(1,k+1)) for x in range(k+3,2*k+3)}
    for x in W:
        if x % 4 != 2:
            continue
        for y in range(x+4,2*k+3,4):
            for b,s in ((3,1),(-1,-1)):
                z = (x+y)//2-b
                if z not in W or z in (x,y):
                    continue
                if (s*(W[x]+W[y]-W[z]))%(1<<m) != 1<<(m-1):
                    continue
                v,d = x//2,(y-x)//2
                small_hits.add((m,x+k,d,b))
                if P[v] and P[y//2] and P[z]:
                    F1 = s*(data[x+1]+data[y+1]-data[z+1])
                    small_units.append((k,m,v,d,b,z,x,y,z,s,s,-s,F1))
assert small_hits == {row[:4] for row in hits if row[6] <= small}
assert sorted(small_units) == sorted(row for row in units if row[0] <= small)
print(f"Independent exhaustive scan through K={small}: {len(small_hits)} patterns, {len(small_units)} units")
print(f"Verified K<={X}: {len(hits)} patterns, {sum(row[8]>0 for row in hits)} active; {len(units)} units")
print(f"Signs by b: {Counter(row[4] for row in units)}. Depths: {len({row[0] for row in units})}. F1=0: {sum(row[-1]==0 for row in units)}.")
