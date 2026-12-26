"""Check the corrected convolution and both signs of a finite strict scan.

Run python3 -B experiments/paired_mobius_law.py from the repository root.
"""
from collections import Counter
from math import isqrt

from paired_power import PAIRS, a, check_partner

m, center, partner, K = PAIRS[0]
X, G = 1 << (m-1), center-partner
limit = 4*X
Y = isqrt(X)//2
assert 4*Y**2 == X and Y > 16 and Y**3 > limit
check_partner(X, K, center, [partner], 2*a(center)+a(center+1))
assert G % 12 == 0 and 2*m < G <= 3*X//40

mu = [0]*(Y+1)
mu[1] = 1
for i in range(1, Y+1):
    for j in range(2*i, Y+1, i):
        mu[j] -= mu[i]


def truncated_convolution(values):
    out = [0]*(limit+1)
    for i in range(1, Y+1):
        if mu[i]:
            for j in range(1, limit//i+1):
                out[i*j] += mu[i]*values[j]
    return out


phi = list(range(limit+1))
visible = [1]*(limit+1)
large = [0]*(limit+1)
largest = [1]*(limit+1)
square = [False]*(limit+1)
sigma = [1]*(limit+1)
for p in range(2, limit+1):
    if phi[p] != p:
        continue
    for n in range(p, limit+1, p):
        phi[n] -= phi[n]//p
        largest[n] = p
        q = p
        while n % (q*p) == 0:
            q *= p
        sigma[n] *= (q*p-1)//(p-1)
        if p <= Y:
            visible[n] *= q
        else:
            large[n] += 1 + (q > p)
            square[n] = q > p

first = truncated_convolution(range(limit+1))
second = truncated_convolution(truncated_convolution(sigma))
F = [2*x-y for x, y in zip(first, second)]
assert F[1:Y**2+1] == phi[1:Y**2+1]


def correction(d):
    if d <= Y:
        return 0
    if d < X:
        return 2*(first[d]-F[d])
    p = largest[d]
    if p <= 16:
        return 0
    q = p
    while d % (q*p) == 0:
        q *= p
    return (q-q//p)*F[d//q]-F[d]


corrected = [0]*(limit+1)
errors = {}
counts = Counter()
for n in range(X, limit+1):
    d = visible[n]
    corrected[n] = F[n]+correction(d)
    diff = phi[n]-corrected[n]
    if large[n] == 2:
        assert diff == (2-square[n])*phi[d]
        counts["equal" if square[n] else "distinct"] += 1
    elif largest[n] <= 16:
        counts["smooth"] += 1
    else:
        assert diff == 0
        counts["exact"] += 1
    if diff:
        errors[n] = diff

length = 2*m
trials = isolated = 0
for n in range(4*((852*X+3999)//4000), 878*X//1000+1, 4):
    for j in range(12):
        t = 3*n-3+j
        actual = approx = 0
        for k in range(1, length+1):
            x = t+k
            actual = 2*actual+phi[x+G]-phi[x]
            approx = 2*approx+corrected[x+G]-corrected[x]
        terms = [sign*errors[x] << (length-k)
                 for nu, sign in ((0, -1), (G, 1))
                 for k in range(1, length+1)
                 if (x := t+nu+k) in errors]
        assert actual-approx == sum(terms)
        trials += 1
        isolated += len(terms) == 1
assert counts["equal"] and counts["distinct"] and isolated
print(X, Y, G, dict(counts))
print("starts", trials, "one nonzero term", isolated)
