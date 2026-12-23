"""Run python3 -B audit.py after the scan. Uses only the standard library."""
import csv
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt


def load(path):
    with open(path, newline="") as f:
        return [tuple(map(int, row)) for row in list(csv.reader(f, delimiter="\t"))[1:]]


@lru_cache(None)
def A(n):
    x, t, d = n, n, 2
    while d*d <= x:
        if x % d == 0:
            t -= t//d
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        t -= t//x
    assert t % 2 == 0
    return t//2


@lru_cache(None)
def tail(e,m):
    return sum(A(e-j) << j for j in range(m)) % (1<<m)


def band(k):
    return (k*k).bit_length()-1


bands,hits,units = (load(f"{f}.tsv") for f in ("bands","hits","units"))
X = bands[-1][2]
assert X & (X+1) == 0
prime = bytearray([1])*(2*X+3)
prime[:2] = b"\0\0"
for p in range(2,isqrt(2*X+2)+1):
    if prime[p]:
        prime[p*p::p] = bytes(len(prime[p*p::p]))

expected = []
for m,e,f,g,d,b,k,l,s,first,last,step,n,first_unit in hits:
    x,y = 1<<(k+1), 1<<(l+1)
    assert d>0 and s in (-1,1) and b==(x+y)//2 + 2*s-1
    assert f==e+2*d and g==e+d-b and len({e,f,g})==3
    assert (tail(e,m)+tail(f,m)-tail(g,m))%(1<<m)==1<<(m-1)
    assert step==2*max(x,y)
    lower = max(isqrt((1<<m)-1)+1, (max(e,f,g)-2+2)//3)
    upper = min(isqrt((2<<m)-1), X, (min(e,f,g)-3)//2)
    assert lower<=first<=last<=upper and first-step<lower and last+step>upper
    assert (last-first)%step==0
    assert (e-first)%(2*x)==x and (f-first)%(2*y)==y and (g-first)%2==1
    successes = []
    for K in range(first,last+1,step):
        v,u,p = (e-K)//x, (f-K)//y, g-K
        if prime[v] and prime[u] and prime[p]:
            assert s*(A(e-K)+A(f-K)-A(p))==1
            F1 = s*(A(e-K+1)+A(f-K+1)-A(p+1))
            expected.append((K,m,e,f,g,k,l,s,v,u,p,F1))
            successes.append(K)
    assert (n,first_unit)==(len(successes),min(successes,default=0))
assert sorted(expected)==sorted(units)
assert len({(K,tuple(sorted((e,f,g)))) for K,m,e,f,g,*_ in units})==len(units)
assert len({row[:9] for row in hits})==len(hits)
next_k = 4
for m,lo,hi,*counts in bands:
    assert lo==next_k and lo<=hi and band(lo)==band(hi)==m
    assert lo==4 or band(lo-1)!=m
    next_k = hi+1
    rows = [h for h in hits if h[0]==m]
    active = [h for h in rows if h[12]]
    sol = [r for r in units if r[1]==m]
    assert counts==([len(rows),len({h[1:4] for h in rows}),
                     len(active),len({h[1:4] for h in active})]
                    +[sum(r[7]==s for r in sol) for s in (1,-1)]
                    +[len({r[0] for r in sol if r[7]==s}) for s in (1,-1)]
                    +[len({r[0] for r in sol}),0,sum(r[-1]==0 for r in sol)])

# Direct, depth-by-depth exhaustion from the two even current indices,
# using full weighted sums, gcd counts for phi, and primality by trial division.
small = min(255,X)
data = [0,0,0]+[sum(gcd(i,n)==1 for i in range(1,n+1))//2 for n in range(3,3*small+3)]
P = [0,0]+[int(all(x%d for d in range(2,isqrt(x)+1))) for x in range(2,2*small+3)]
small_units = []
for K in range(4,small+1):
    m = band(K)
    W = {x: sum(data[x+j] << (K-j) for j in range(1,K+1)) for x in range(K+3,2*K+3)}
    even = [x for x in W if x%2==0 and P[x//(x&-x)]]
    for x in even:
        for y in even:
            if y<=x:
                continue
            for s in (1,-1):
                # Solve F0=1 for the incoming odd prime p.
                p = 2*(data[x]+data[y]-s)+1
                if p not in W or not P[p] or p in (x,y):
                    continue
                if s*(W[x]+W[y]-W[p])%(1<<m)!=1<<(m-1):
                    continue
                F1 = s*(data[x+1]+data[y+1]-data[p+1])
                k,l = (x&-x).bit_length()-2,(y&-y).bit_length()-2
                small_units.append((K,m,K+x,K+y,K+p,k,l,s,x>>(k+1),y>>(l+1),p,F1))
assert sorted(small_units)==sorted(r for r in units if r[0]<=small)
print(f"Independent exhaustive scan through K={small}: {len(small_units)} units")
print(f"Verified K<={X}: {len(hits)} patterns, {sum(h[12]>0 for h in hits)} active; {len(units)} units")
print("Distinct endpoints (all, active):",len({h[1:4] for h in hits}),len({r[2:5] for r in units}))
print("Total depths:",len({r[0] for r in units}),"F1=0:",sum(r[-1]==0 for r in units))
print("Counts by sign:",Counter(r[7] for r in units))
print("Units per covered depth:",Counter(Counter(r[0] for r in units).values()))
print("By (k,l,s):",Counter(r[5:8] for r in units).most_common(10))
print("By (k,l):",Counter(r[5:7] for r in units).most_common(10))
print("By (m,e,f,g):",Counter(r[1:5] for r in units).most_common(10))
print("Lowest and highest depths:",min(units,default=None),max(units,default=None))
