"""Exact grid upper bounds in paired-intact-shifts.md, Section 9."""

from fractions import Fraction as F
from math import factorial

lo,hi=F(314159,100000),F(314160,100000)
scale=10**7


def up(x):
    return -((-x*scale).__floor__())


def cos_table(n):
    def value(j):
        z=2*lo*min(j,n-j)/n
        return up(sum((-1)**k*z**(2*k)/factorial(2*k) for k in range(11)))
    return [value(j) for j in range(n)]


if not __debug__:
    raise SystemExit('Run without -O to check assertions.')

P=[up(hi**2/18-2*lo**2*F(min(j,64-j),64)**2/3) for j in range(64)]
for ell,saving in [(2,432),(3,478),(4,491)]:
    Q=2**ell
    N=64*Q
    cos=cos_table(N)
    err=hi**2/2*(F(1,3*64**2)+F(Q**2-1,3*N**2)+F(ell,256**2))
    best=F(0)
    for c in range(129):
        v=[sum(cos[((1<<k)*y+c*(N//256))%N] for k in range(ell))
           for y in range(N)]
        total=0
        for x in range(64//Q):
            w=[P[x+j*(64//Q)] for j in range(Q)]
            total+=sum(max(w[j]+v[(y+64*j)%N] for j in range(Q))
                       for y in range(N))
        best=max(best, F(total,64**2*scale)+err)
    assert ell-best > F(saving,1000)
    print("run length", ell, "deficit exceeds", saving, "/ 1000")


for c, threshold in ((F(107,100), 83404), (F(11,10), 79964)):
    q = c**-8
    value = 1 - (1-q)*(305 + 127*q + 46*q*q + 13*q**3)/1000
    assert value < F(threshold,100000)
    print("exponent", c, "upper below", threshold, "/ 100000")
