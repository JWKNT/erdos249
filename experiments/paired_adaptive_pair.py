"""Exact four-step and absolute projection estimates in paired-intact-adaptive-pair.md.

Run with assertions enabled and NumPy installed. The CSV provides feasible
witnesses. No optimization package is needed. Float conversions are only for
printed diagnostics.
"""
from fractions import Fraction as F
from math import ceil, factorial, isqrt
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


def check_omitted_and_gram():
    # ln(2) = 2 arctanh(1/3). The remaining terms form a geometric majorant.
    low = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(12))
    high = low + F(9, 4*25*3**25)
    rho_lo, rho_hi = F('.83498887'), F('.834989')
    assert rho_lo < sum((-1/(8*low))**j/factorial(j) for j in range(10))
    assert rho_hi > sum((-1/(8*high))**j/factorial(j) for j in range(11))
    assert rho_lo-F('.5325') > F('.30248')
    assert rho_hi-F('.626') < F('.21')
    assert F('.626') < 3*rho_lo/4
    assert F('3.39')*rho_lo > F('2.292')
    assert F('.0041')+2*F('.0000024') < F('.005')
    assert (rho_lo-F('.27'))**2 > F('1.005')-F('.8346')**2
    error = F('.00036')+F('.00254')+F('.000053')/F('.636')
    assert F('.0041')+2*error < F('.011')
    assert F('1.011') < 2*F('.712')**2
    assert rho_lo-F('.712') > F('.122')
    assert rho_lo-F('.8346') > F('.0003')


def check_rectangles():
    """Weights are constant on each rectangle. Check both endpoints in s."""
    n, width, denominator, scale = 512, 256, 10**5, 10**8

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
        debit = v*width*(cosine[(grid+n//2) % n] + 21*scale//100)
        shifts = (grid[None, :]-np.arange(a, b+1)[:, None]) % n
        moments = sum(k*4**j for j, k in enumerate(weights))
        for w in (lo, hi):
            score = w*signal + (width-w)*signal[shifts] + debit
            vertex = F(int(score.max()), width*denominator*scale)
            error = F(5*((2*width-w)*moments+width*v), n*n*width*denominator)
            bounds.append(vertex+error)
    assert cover.all() and len(table) == 217
    assert max(bounds) < F('.302244')
    print('Rectangle count and bound', len(table), float(max(bounds)))
    p, gamma = F('.232'), F('2.292')
    assert (F('5.13')-gamma)*p > F('.6575')
    assert F('.5325')-gamma*p-F('.0001') > F('.0006')


def root_lo(x):
    m = 10**12
    return F(isqrt(int(x*m*m)), m)


def support(k):
    """Upper bound for max sqrt(1-r^2) (1+2kr), with 0 <= r <= 1."""
    eps = F(1, 10**12)
    q = 1+root_lo(1+32*k*k)
    vmin, vmax = 4*k/(q+eps), 4*k/q
    return (root_lo(1-vmin*vmin)+eps)*(1+2*k*vmax)


def potential(x):
    return x*(4015264+x*(46841+x*(-6943788+2214520*x)))/10**6


def projection_upper(x):
    t = -(x*PI_LO)**2
    k = 2*sum(t**j/factorial(2*j) for j in range(9))
    s = PI_HI*sum(t**j/factorial(2*j+1) for j in range(9))
    assert k >= 0 and s > 0
    h = s*support(k)
    if x == 0:
        return h-F('4.015264')
    return h+(potential(x)-potential(min(2*x, 1-2*x)))/x


def check_projection():
    n = 4096
    bound = max(projection_upper(F(i, n)) for i in range(n//2+1))
    full = bound+F(2800, 8*n*n)
    assert bound < F('4.579558') and full < F('4.5797')
    assert F('4.5797')+2*(7+PI_HI)/100000 < F('4.58')
    assert F('4.58')*F('.5002') < F('2.292')
    assert F('4.58')*F('.5458') < F('2.5')
    print('Vertex and full bounds', float(bound), float(full))


def check_cosine_loss():
    n = 16
    upper = sum((1 if i in (0, n) else 2)*support(F(2*i, n))
                for i in range(n+1))/(n*PI_LO)
    assert upper < F('1.13573')
    assert (1-F('.83498887'))*(1+upper) < F('.3525')
    for gamma, p, c in ((F('.6013'), F('.8849'), F('.5325')),
                        (F('.6392'), F('.978'), F('.6255'))):
        assert (1-gamma)*p > F('.3527')
        assert c-gamma*p-F('.0001') > F('.00025')
    print('Trapezoidal upper bound', float(upper))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    check_pi()
    check_omitted_and_gram()
    check_rectangles()
    check_projection()
    check_cosine_loss()
