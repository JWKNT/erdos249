#!/usr/bin/env python3
"""Exact checks for paired-intact-two-primes.md. Run with Python 3 and NumPy."""

from fractions import Fraction as F
from math import comb, factorial

import numpy as np

import paired_grid_sharp as grid

check = grid.check
PI = F("3.1415926536")
K, L, CENTER = F(".0743"), F(".1825"), F("1.021")
X, Y, COST, GAMMA = F(".264"), F(".078"), F(".0731"), F(".00375")

# Row units are .001, .01, then .00005 for every vector component.
ROWS = [
    (2521, 7257, (1920, 2600, 500, 110), (0, 400, 360, 160)),
    (2130, 5189, (2800, 2600, 300, 100), (200, 800, 100, 160)),
    (1561, 2343, (5260, 1830, 140, 65), (800, 1560, 120, 60)),
    (1284, 1400, (6800, 1060, 220, 25), (3000, 780, 300, -40)),
    (1183, 1051, (7480, 700, 200, 40), (4400, 500, 0, 0)),
    (1083, 742, (8160, 440, 80, 80), (6400, 0, 0, 0)),
]


def verify_constants():
    grid.verify_constants()
    lo, hi = F(".83498887"), F(".83498888")
    check((1+lo**2)/2 < F(".848603208"), "lower atom bound")
    check((1+hi**2)/2 > F(".848603209"), "upper atom bound")
    slo, shi = F(".95591696"), F(".95591698")
    mass = F(".05369")
    check(slo**4 < lo < hi < shi**4, "single-site atom")
    check(2*slo**11*(1-shi) > mass, "isolated events")
    check(2*(1-slo)*shi**11/lo < F(".065"), "fraction in atom")
    check(1/(2*(1-F(".065"))) < F(".535"), "auxiliary sample")
    check(2*K*(1-lo)/mass < F(".458") < 1-X-Y, "conditional variance")
    charge = K*F(".6")*32*hi/mass*F(".5")*F(".8")*F(".535")
    check(charge < F("4.75") < F(".2")*(lo/(1-lo))**2, "atom variance")
    check(2*hi*F(".0988") < 1-hi, "linear score")
    check(4/F("3.1415926535") < F("1.274"), "support")
    upper = F(".848603209")-(1-hi)**2*COST/2+(X+Y)*hi*(1-lo)*GAMMA
    check(upper < F(".847785"), "mean bound")
    print("Constants passed", flush=True)


def verify_haar():
    # The diagonal of each triangle has constant difference of the coordinates.
    r, histories, scale = 256, 128, 1 << 30
    m = r*histories
    check((PI**26/factorial(26)+F(1, 10**10))*scale < 1, "cosine enclosure")

    def unit(i):
        x = PI*min(i, 2*r-i)/r
        return int(scale*sum((-1)**(j+1)*x**(2*j)/factorial(2*j) for j in range(1, 13)))

    d = np.array([unit(i) for i in range(2*r)], dtype=np.int64)
    j = np.arange(2*r)
    cost = d[None, :]+d[(j[:, None]-j[None, :]) % (2*r)]-d[:, None]

    def expand(table):
        n, k = table.shape
        out = np.empty((2*n, 2*k), dtype=np.int64)
        out[::2, ::2] = table
        out[1::2, ::2] = (table+np.roll(table, -1, axis=0))//2
        out[::2, 1::2] = (table+np.roll(table, -1, axis=1))//2
        out[1::2, 1::2] = (table+np.roll(table, (-1, -1), axis=(0, 1)))//2
        return out

    table = np.zeros((m, r), dtype=np.int64)
    for _ in range(30):
        scores = (table.reshape(-1, r, r)+cost[::2, ::2]).reshape(m, r)
        half = np.minimum(scores[:, :r//2], scores[:, r//2:])
        half -= half[:, :1].copy()
        table = expand(np.minimum(half[:m//2], half[m//2:]))
        check(abs(table).max() < 100*scale, "Haar table size")

    # Use row blocks to avoid materializing the whole fine grid.
    del scores, half
    total = 0
    for start in range(0, m, r):
        block = table[np.arange(start, start+r+1) % m]
        fine = expand(block)[:2*r]
        terminal = table[np.arange(2*start, 2*start+2*r) % m]
        values = fine+cost-np.tile(terminal, (1, 2))
        total += int(values.min(axis=1).sum())
    check(-F(total, 2*m*scale)+F(8, scale)+PI**2/(4*r*r) < GAMMA, "Haar bound")
    print("Haar row minima passed", total, flush=True)


def verify_lag():
    # The cosine and sinc approximation errors are both at most eps.
    eps = F(6**42, factorial(42))
    check(eps < F(1, 10**14), "Taylor errors")
    check(2*(K+L)*F(28, 3)+F(2, 3) < 6, "second derivative")
    check((1-2*K)*(1+2*L)-(K+L)-F(1, 4) > 0, "outside lag mesh")
    for i in range(201):
        t = F(i, 100)
        c = sum((-9*t*t)**j/factorial(2*j) for j in range(21))
        s = sum((-t*t)**j/factorial(2*j+1) for j in range(21))
        det = (1-2*K)*(1+2*L)+2*(K+L)*s*c-s*s
        check(det > F(".0001")+6*eps, ("lag", i))
    print("Lag mesh passed", flush=True)


def add(a, b, factor=1):
    out = [0]*max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += factor*x
    return out


def multiply(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def divide_by_one_minus_x(a):
    out = a.copy()
    for i in range(1, len(out)):
        out[i] += out[i-1]
    check(out.pop() == 0, "division remainder")
    return out


def verify_polynomial(bound, weight, sine, cosine):
    check(weight*sum(x*x for x in sine+cosine) <= 200*20000**2, "vector norm")
    check(sum((2 << j)*x for j, x in enumerate(sine)) == 20000, "derivative")
    t, u = [0, 1], [1]
    c, s = [-20000, 20000], [20000]
    for a, b in zip(sine, cosine):
        t, u = add(multiply([2], multiply(t, t)), [-1]), multiply([2], multiply(t, u))
        c = add(c, add([1], t, -1), b)
        s = add(s, u, -a)
    c, s = divide_by_one_minus_x(c), divide_by_one_minus_x(s)
    residual = add(multiply(c, c), multiply([1, 0, -1], multiply(s, s)))
    poly = add([(bound*20)**2], residual, -1)
    n, m = len(poly)-1, 128
    for i in range(-m, m):
        # Power coefficients of m^n times poly((i+x)/m), then Bernstein.
        g = [sum(poly[k]*comb(k, j)*i**(k-j)*m**(n-k) for k in range(j, n+1))
             for j in range(n+1)]
        for k in range(n+1):
            value = sum(F(g[j]*comb(k, j), comb(n, j)) for j in range(k+1))
            check(value >= 0, ("residual", bound, i, k))


def verify_local():
    for row in ROWS:
        verify_polynomial(*row)
    print("Six residual polynomials passed", flush=True)
    n = 5000
    for i in range(n):
        t, b = F(i, n), F(i+1, n)
        r = F(".274")/max(1-2*b, F(".274"))
        w = max(F(c, 100)*max(0, 1-b*(1+F(m, 1000)))**2 for m, c, _, _ in ROWS)
        a0 = K-L*(1-CENTER)**2-COST
        a1 = 2*X*t-2*K+2*L*(CENTER-1)*(1-2*b)
        a2 = Y*w-X*((1-t)**2+b*b)+K-L*max((1-2*t)**2, (1-2*b)**2)
        check(a0 > 0 and a0+a1*r+a2*r**2 > 0, ("endpoint", i))
        if a1 < 0 < 2*a2*r+a1:
            check(4*a0*a2 > a1**2, ("interior", i))
    print("Local inequality passed", n, "intervals", flush=True)


if __name__ == "__main__":
    verify_constants()
    verify_haar()
    verify_lag()
    verify_local()
