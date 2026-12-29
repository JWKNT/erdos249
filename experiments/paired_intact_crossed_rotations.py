"""Exact three-start cost bound for four independently rotated units."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

L, N, S = 8, 96, 10**6
A, B, C = 5, 3, 2
T = A + B + C
assert N % L == 0


def atan_bounds(x):
    y = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(16))
    return y, y + x**33 / 33


p, q = atan_bounds(F(1, 2))
r, s = atan_bounds(F(1, 3))
pi_lo, pi_hi = F(314159, 100000), F(22, 7)
assert pi_lo < 4*(p+r) < 4*(q+s) < pi_hi


def table(j):
    # Cosine is decreasing through pi. Its degree-24 Taylor polynomial
    # is an upper bound there by the alternating remainder.
    x = 2 * pi_lo * min(j, N-j) / N
    c = sum((-1)**r * x**(2*r) / factorial(2*r) for r in range(13))
    return (S*(1-c)) // 1


D = np.array([table(j) for j in range(N)], dtype=np.int32)
assert 0 <= D.min() <= D.max() <= 2*S
assert 8*T*S < 2**31 and 8*T*S*N < 2**63

# The index aL+b specifies mismatches a/L, b/L.
Q = L*L
x = np.arange(N)
diff = (x[:, None] - x[None, :]) % N
a, b = divmod(np.arange(Q)[:, None], L)
g = (A*D[None, :] + B*D[(2*x[None, :] - a*(N//L)) % N]
     + C*D[(4*x[None, :] - (2*a+b)*(N//L)) % N])

# Costs for two sites at each possible sum. Only sorted pairs are used.
H = np.empty((Q, Q, N), dtype=np.int32)
for a, b in combinations_with_replacement(range(Q), 2):
    H[a, b] = np.min(g[a][None, :] + g[b][diff], axis=1)

# Sum the constrained minima for four sites. Simultaneous negation
# only permutes the N possible sums.
rev = [(-a % L)*L + (-b % L) for a in range(L) for b in range(L)]
minimum = 100*S*N
for sites in combinations_with_replacement(range(Q), 4):
    if sites > tuple(sorted(rev[v] for v in sites)):
        continue
    a, b, c, d = sites
    costs = H[a, b][None, :] + H[c, d][diff]
    value = int(np.min(costs, axis=1).sum(dtype=np.int64))
    if value < minimum:
        minimum, point = value, sites

R = A + 4*B + 16*C
M = B + 5*C - F((2*B+8*C)**2 + (4*C)**2, R)
error = 2*pi_hi**2 * (F(R, T*N*N) + M/(T*L*L))
lower = F(minimum, T*S*N) - error
print(minimum, point, float(lower), float(1-lower/4))
assert minimum == 753088070 and lower > F(717898, 1000000)
