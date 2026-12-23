"""Finite checks before the disjoint-pair replacement. Standard library only."""
from functools import lru_cache
from math import gcd, isqrt


@lru_cache(None)
def phi(n):
    a, m = n, n
    for p in range(2, isqrt(n)+1):
        if m % p == 0:
            a -= a // p
            while m % p == 0:
                m //= p
        if p*p > m:
            break
    return a if m == 1 else a - a//m


def a(n):
    return phi(n)//2


def T(v):
    assert v % 18 == 11
    p = 2*v
    b = 2*(p-1)//3
    y = {p-1: 2, p: 3, p+2: -1, b: -4, b+2: 1}
    z = {p: -1, p+1: -2, p+2: -1, b+1: 2, b+2: 1}
    assert sum(a(i)*c for i, c in y.items()) == 3*a(v)
    return y, z


def D(s):
    assert s % 532350 == 12689
    u = (s-14)//195
    b, c = 14*(1+15*u), 13*(1+14*u)
    y = {s-1: 6, s: -1, s+1: -1, b: -6, b+1: 3, c: -2, c+1: 1}
    z = {s: -3, s+1: -1, b+1: 3, c+1: 1}
    assert sum(a(i)*d for i, d in y.items()) == -a(s)
    return y, z


X = 2322542074
q, r = 2283431231, 32473361
s = 3*q - 120*r + 116
assert q % 532350 == 182081 and r % 532350 == 11
assert 983*X < 1000*q < 985*X and 768*X < 55000*r < 770*X
assert all(phi(p) == p-1 for p in (q,r,s))
assert all(gcd(n, 532350) == 1 for n in (q,r,s))
print("Prime triple", q,r,s)
Y, Z = {}, {}
for (y,z), sign in zip((T(q),T(55*r),D(s)), (1,-1,1)):
    Y.update({i: c*sign for i,c in y.items()})
    Z.update({i: c*sign for i,c in z.items()})
assert len(Y)==17 and len(Z)==14 and sum(map(abs,Y.values()))==42
assert sum(c*a(i) for i,c in Y.items()) == 1
assert min(Y)>101*X//100+2 and max(Y)<=2*X+2
print("F0 = 1, absolute sum 42, weighted offsets 14")


def label(e, m):
    return sum(a(e-j) << j for j in range(m))


def check_labels(X, Y, Z):
    for K in (X, X+1, 101*X//100):
        for m in (1, 8, 33, 62):
            lhs = sum(c*label(i+K, m) for i,c in Y.items())
            rhs = sum(c*a(i+K) for i,c in Z.items())
            assert (lhs-rhs) % (1<<m) == 0
    print("Checked the endpoint reduction at 3 depths and 4 precisions")


check_labels(X, Y, Z)


def third_group(s):
    assert s % 21600 == 1013
    P = 33*s
    A, B, C = 3*(P-1)//4, (9*P+3)//16, (9*P+19)//10
    y = {P-1: -2, P: -5, P+1: 3, A: 2, A+1: -1, B: 2, B+1: -1, C: 1, C-1: -2}
    z = {P: 1, P+1: 3, A+1: -1, B+1: -1, C: 1}
    assert sum(a(i)*c for i, c in y.items()) == -100*a(s)
    return y, z


X = 4562714
q, r, s = 4268189, 4405547, 260213
assert q % 90 == 29 and 3*(q+r) == 100*s-92
assert 935*X < 1000*q < 936*X and 965*X < 1000*r < 966*X
assert all(phi(p) == p-1 for p in (q,r,s))
print("Prime triple", q,r,s)
Y, Z = {}, {}
for y, z in (T(q),T(r),third_group(s)):
    Y.update(y)
    Z.update(z)
assert len(Y)==19 and len(Z)==15 and sum(map(abs,Y.values()))==41
assert sum(c*a(i) for i,c in Y.items()) == 1
assert min(Y)>101*X//100+2 and max(Y)<=2*X+2
print("F0 = 1, absolute sum 41, weighted offsets 15")
check_labels(X, Y, Z)
