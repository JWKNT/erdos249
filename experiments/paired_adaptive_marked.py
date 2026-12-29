"""Exact checks for the marked trials in paired-intact-adaptive-pair.md.

Run with assertions enabled and NumPy installed. All checks use either
rational arithmetic or integers. Floating point is for diagnostics only.
"""

from fractions import Fraction as F
from math import ceil, factorial

import numpy as np


def arctan_series(d, n):
    """Partial sum for arctan(1/d) through power 2n+1."""
    return sum(F((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(n+1))


def psi_upper(t):
    assert 0 <= t <= 3
    partial = sum(t**i/(i*factorial(i)) for i in range(1, 26))
    return partial + 2*t**26/(26*factorial(26))


def check_transfer():
    """Single-budget instance of the tilted moment comparison."""
    g, a, beta, t, level = map(F, ('.4', '3', '.05', '2.7', '.799'))
    logs = (
        psi_upper(a) - a*g/beta,
        psi_upper(t) - t*(level-g)/(2*beta),
        psi_upper(t) + psi_upper(t/2) - t*level/(2*beta),
        3*psi_upper(t) - t*level/beta,
    )
    limits = list(map(F, ('.00000015', '.015', '.0000022', '.00000000007')))
    for x, limit in zip(logs, limits):
        assert x < 0
        assert 1/sum((-x)**i/factorial(i) for i in range(100)) < limit
    tail, p_max, m1, m2 = limits
    error = tail + m1 + m2/(1-p_max)
    assert error < F('.0000024')
    print("Transfer excess", float(error))


def check_envelope():
    """Integrate the maximum in the free turn before maximizing the offset."""
    n, scale = 512, 10**7
    pi_lower = F('3.141592653589')
    assert 16*arctan_series(5, 15) - 4*arctan_series(239, 14) > pi_lower
    assert (16*arctan_series(5, 14) - 4*arctan_series(239, 15))**2 < 10

    def cosine_upper(k):
        x = 2*pi_lower*min(k, n-k)/n
        return ceil(scale*sum((-x*x)**j/factorial(2*j) for j in range(11)))

    values = [cosine_upper(i) for i in range(n)]
    assert max(map(abs, values)) <= scale+1
    assert 27*(scale+1) < 2**31 and 27*n*(scale+1) < 2**62
    c = np.array(values, dtype=np.int32)
    x, z = np.arange(n)[:, None], np.arange(n)[None, :]
    first = 15*c[(z-x) % n] + 8*c[z]
    peak = max(
        int((first + 4*c[(2*z+d) % n]).max(axis=1).sum(dtype=np.int64))
        for d in range(n)
    )
    upper = F(peak, 4*n*scale) + F(5*(30+8+20), 4*n*n)
    assert peak == 88484799911
    assert upper < F('4.320824')
    print("Grid numerator and envelope bound", peak, float(upper))


def check_boost():
    """The split-weight lower bound follows from a positive quadratic."""
    total, miss = F('4.331'), F('.0041')
    assert F('2.01')/500/F('.995') < miss
    assert (1-miss)*F('4.320824') + (miss+F('.0000024'))*F('6.75') < total
    g, b, u, target = map(F, ('.5325', '.82876', '.8346', '.4753'))
    p = g - F('.83498') + total/3
    linear = g - target - p - u*F('1.25')
    constant = u*p - b*(g-target)
    discriminant = linear**2 - 5*constant
    assert discriminant < F('-.00001')
    threshold, gamma = F('.22075'), F('2.151')
    assert (F('5.13')-gamma)*threshold > F('.6575')
    assert target-gamma*threshold-F('.0001') > F('.00036')
    print("Split-weight discriminant", float(discriminant))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_transfer()
    check_envelope()
    check_boost()
