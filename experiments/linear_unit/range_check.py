"""Check the fixed arithmetic for larger.md and growing.md, using Python 3.9+."""
from fractions import Fraction as F
from math import gcd, lcm, prod

A = (372, 369, 308, 305)
B = (0, 3, 0, 3)
base = 4252287732
R = lcm(*A)
L = 6*R
assert R == 1074579660 and L == 6447477960
rows = [
    (0, 2, 0, 77, 93, 148453, 225090, 1, 3*7*11*31, 60),
    (1, 3, 0, 305, 369, 37783, 57288, 1, 3*5*41*61, 240),
    (0, 1, 1, 123, 124, 92934, 140910, 6, 31*41, 120),
    (2, 3, 1, 305, 308, 45266, 68634, 2, 5*7*11*61, 240),
]


def factors(n):
    d = 2
    while d*d <= n:
        if n%d == 0:
            yield d
            while n%d == 0:
                n //= d
        d += 1
    if n > 1:
        yield n


def phi(n):
    for p in factors(n):
        n -= n//p
    return n


assert all((base+b)%a == 0 and L%a == 0 for a, b in zip(A, B))
for i, j, h, m, n, x, y, req, avoid, ratio in rows:
    assert x%req == y%req == 0 and gcd(req, avoid) == 1
    for k, c in [(i,m), (j,n)]:
        assert base+B[k]+h*A[k] == x*c*A[k]
        assert L == y*c*A[k]
        assert all(req%p == 0 or avoid%p == 0 for p in factors(c))
        assert phi(req*c) == ratio*phi(req)

primes = list(factors(L))
assert primes == [2,3,5,7,11,31,41,61]
assert R//A[0]%2 == 1
for p, count in zip(primes, [2,3,2,4,8,28,38,58]):
    good = []
    for u in range(p):
        endpoints = [(base+L*u+b)//a+2 for a,b in zip(A,B)]
        if p == 3:
            assert [n%3 for n in endpoints] == [1,1,2,2]
        if all(n%p for n in endpoints) and all((x+y*u)%p or d%p
                for _,_,_,_,_,x,y,_,d,_ in rows):
            good.append(u)
    assert len(good) == count
    if p%2:
        unit = [i for i,a in enumerate(A) if (R//a)%p]
        assert len(unit) == 1
        if p == 3:
            assert unit == [1]
    if p == 5:
        assert good == [0,2] and unit == [3]
        assert {sum(v) % 5 for v in [(a,b,c)
               for a in [0,3] for b in [0,3] for c in [0,4]]} == set(range(5))

k = F(101,100)
assert all(F(a,b) > F(609,607) for a,b in zip(A,A[1:]))
assert 607 > A[0]*k and 609 < 2*A[-1]
size = F(3,2)*(2+F(608,372)/k+F(608,305)/k)
assert size > F(67,8)
low = F(99999,100000)*size/3 - F(3,100000)
assert low > F(2795,1000)
assert F(2795-2,1000) > F(67,24)
print("Cofactors, local classes, step units and real margins verified.")
print("Three-copy limit and coarse one-copy lower bound", float(size), float(low))
