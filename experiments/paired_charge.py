"""Exact angular tests for paired-intact-charge.md.

Run with assertions enabled and NumPy installed. The CSV provides feasible
witnesses. No optimization package is needed. Float conversions are only for
printed diagnostics.
"""
from fractions import Fraction as F
from math import ceil, factorial
from pathlib import Path

import numpy as np


PI_LO, PI_HI = F('3.14159265'), F('3.14159266')


def arctan_bounds(m):
    lower = sum(F((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(20))
    return lower, lower + F(1, 41*m**41)


def check_pi():
    a, b = arctan_bounds(2)
    c, d = arctan_bounds(3)
    assert PI_LO < 4*(a+c) < 4*(b+d) < PI_HI


def check_thresholds():
    # ln(2) = 2 arctanh(1/3). The remaining terms form a geometric majorant.
    low = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(12))
    high = low + F(9, 4*25*3**25)
    rho_lo, rho_hi = F('.83498887'), F('.834989')
    assert rho_lo < sum((-1/(8*low))**j/factorial(j) for j in range(10))
    assert rho_hi > sum((-1/(8*high))**j/factorial(j) for j in range(11))
    assert rho_lo-F('.60298')-F('2e-6') > F('.2778')*rho_lo > F('.23')
    assert F('3.39')*rho_lo > F('2.451')
    s, q, a = F('.543'), F('.457'), F('.23')
    assert s/q > F('1.09')**2
    assert (1-2*a*F('1.09'))**2-2*(s-q)*a*a/q < a
    assert (s-q)+2*q*F('.156') < a
    assert F('1.732')**2 < 3 and F('1.414')**2 < 2
    assert 1/(4*F('1.414')) + (1-F('1.732')/2)/2 < F('.25')


def check_three_times():
    for value, distance, endpoints in [
        (156, F(7, 17), [156, 250, 270, 273, 274]),
        (171, F(2, 5), [171, 191, 211, 231, 251, 271, 291, 310]),
    ]:
        b, y = F(value, 1000), PI_LO*distance
        assert sum((-y*y)**k/factorial(2*k) for k in range(13)) < F(endpoints[-1], 1000)
        for left, right in zip(endpoints, endpoints[1:]):
            l, r = F(left, 1000), F(right, 1000)
            assert 1-8*r*r+8*r**4 > b
            q = (1-b/(1-2*l*l))/2
            t = (1-b/(1-8*l*l+8*l**4))/8
            assert b > r*q and (b-r*q)**2*(1-q) > t*(r-b)**2


def check_rectangles():
    """Weights are constant on each rectangle. Check both endpoints in s."""
    n, width, denominator, scale = 1024, 512, 10**5, 10**8

    def upper(i):
        x = 2*PI_LO*min(i, n-i)/n
        return ceil(scale*sum((-x*x)**k/factorial(2*k) for k in range(13)))

    values = [upper(i) for i in range(n)]
    assert max(map(abs, values)) <= scale+1
    assert 8*width*denominator*(scale+1) < 2**62
    cosine = np.array(values, dtype=np.int64)
    grid = np.arange(n)
    powers = cosine[(grid[None, :] * (1 << np.arange(4)[:, None])) % n]
    cover = np.zeros((width//2, n//2), dtype=bool)
    bounds = []
    table = Path(__file__).with_suffix('.csv').read_text().splitlines()
    for row in table:
        lo, hi, a, b, *weights, v = map(int, row.split(','))
        assert width//2 <= lo < hi <= width and 0 <= a < b <= n//2
        assert len(weights) == 4 and min(weights) >= 0 and sum(weights) == denominator
        assert 0 <= v <= 2*denominator
        cover[lo-width//2:hi-width//2, a:b] = True
        signal = np.array(weights, dtype=np.int64) @ powers
        # Use a half turn to give an upper bound for minus the cosine.
        debit = v*width*(cosine[(grid+n//2) % n] + 171*scale//1000)
        shifts = (grid[None, :]-np.arange(a, b+1)[:, None]) % n
        moments = sum(k*4**j for j, k in enumerate(weights))
        for w in (lo, hi):
            score = w*signal + (width-w)*signal[shifts] + debit
            vertex = F(int(score.max()), width*denominator*scale)
            error = F(5*((2*width-w)*moments+width*v), n*n*width*denominator)
            bounds.append(vertex+error)
    assert cover.all() and len(table) == 259
    assert max(bounds) < F('.277584')
    print('Rectangle count and bound', len(table), float(max(bounds)))


def check_weights():
    for row in [
        ('2.451', '5.13', '.6575', '.2455', '.60298'),
        ('2.191', '5.13', '.6575', '.224', '.4915'),
        ('.6303', '1', '.3527', '.955', '.60298'),
    ]:
        gamma, a, loss, p, threshold = map(F, row)
        assert (a-gamma)*p > loss
        assert threshold-gamma*p-F('.0001') > F('.0005')
    assert F('4.58')*F('.5351') < F('2.451')
    # Adaptive Pair §5 with the stronger threshold. Verify positivity
    # at every x of (c-d)(x-b) - (x-u)(k-1.25x).
    c, d = F('.60298'), F('.4915')
    u, b = F('.8346'), F('.82876')
    k = c-F('.83498')+F('4.331')/3
    linear = c-d-k-F('1.25')*u
    constant = u*k-(c-d)*b
    assert linear**2-5*constant < 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check_pi()
    check_thresholds()
    check_three_times()
    check_rectangles()
    check_weights()
    print('Angular and adaptive comparisons passed.')
