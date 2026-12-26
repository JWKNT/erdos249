"""Integer certificate for the 12 doubling weights in paired-grid-doubling.md."""

from math import factorial as f
from fractions import Fraction as F
import numpy as np

if not __debug__:
    raise SystemExit("Run without -O to check assertions.")

M, J, q = 16384, 12, 10**6
a = [(J-j)**2 for j in range(J)]
B = 10**9*M
A = f(16)*B**16
c = []
for r in range(M//2+1):
    t = 2*3141592653*r
    y = sum((-1)**j*(f(16)//f(2*j))*t**(2*j)*B**(16-2*j)
            for j in range(9))
    c.append((q*y+A-1)//A)
c += c[-2:0:-1]
g = [sum(a[j]*c[(r<<j)%M] for j in range(J)) for r in range(M)]
assert 2 * max(map(abs, g)) < 2**62
v = np.array(g, dtype='int64')
u = np.array(g+g, dtype='int64')
def mx(d):
    return int(np.max(v+u[d:d+M]))
total = mx(0)+mx(M//2)+2*sum(mx(d) for d in range(1,M//2))
assert total == 10727778631406
grid = F(total,q*M*sum(a))
error = F(22,7*M)**2*sum(w*4**j for j,w in enumerate(a))/sum(a)
assert grid + error < F(10081,10000)

print("grid numerator", total, "upper bound", grid + error)
