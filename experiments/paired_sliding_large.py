"""Integer and rational checks for paired-intact-sliding-large.md.

Requires NumPy. Run with assertions enabled. Floating point numbers are
only used in the printed diagnostics.
"""

from fractions import Fraction as F
from itertools import product
from math import ceil, factorial

import numpy as np


GRID = 192
PI_LOWER = F(3141592653589793, 10**15)


def arctan_series(d, k):
    return sum(F((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(k+1))


def check_pi():
    assert 16*arctan_series(5, 15) - 4*arctan_series(239, 14) > PI_LOWER
    upper = 16*arctan_series(5, 14) - 4*arctan_series(239, 15)
    assert upper < F('3.14160') and upper**2 < 10


def psi_upper(t):
    assert 0 <= t <= 3
    partial = sum(t**i/(i*factorial(i)) for i in range(1, 26))
    return partial + 2*t**26/(26*factorial(26))


def moment_row(b, g, a, t, bounds):
    beta = F('.05')
    level = F('.799')
    logs = (b*psi_upper(a)-a*g/beta,
            b*psi_upper(t)-t*(level-g)/(2*beta),
            b*(psi_upper(t)+psi_upper(t/2))-t*level/(2*beta),
            3*b*psi_upper(t)-t*level/beta)
    bounds = list(map(F, bounds))
    for x, bound in zip(logs, bounds):
        assert x < 0
        assert 1/sum((-x)**i/factorial(i) for i in range(100)) < bound
    tail, p, first, second = bounds
    return tail, first + second/(1-p)


def check_moments():
    tail2, cost2 = moment_row(2, F('.38'), F('2.4'), F(2),
                              ('.00036', '.364', '.00254', '.000053'))
    tail3, cost3 = moment_row(3, F('.36'), F('1.5'), F(1),
                              ('.0215', '.647', '.0978', '.0163'))
    assert tail2 + cost2 < F('.003')
    assert F('1.73205')**2 < 3
    haar_lower = 3*F('1.73205')/(2*F('3.14160'))
    miss = F('.0011')
    assert F('.001')/F('.999') < miss
    main = (1-miss)*F('.8083') + miss
    correction = (1-miss)*(F('.8083')+F('.05')-F('.95')*haar_lower) + miss*F('.10')
    assert main < F('.80852') and correction < F('.0730')
    upper = F('.80852') + F('.47')*F('.003') + F('.10')*tail3 + F('.073')*cost3
    assert upper < F('.823')
    print("Two-start error, three-start correction, final bound",
          float(tail2 + cost2), float(correction), float(upper))


def cosine_table(scale, dtype):
    def upper(i):
        t = PI_LOWER*min(i, 2*GRID-i)/GRID
        return ceil(scale*sum((-t*t)**j/factorial(2*j) for j in range(11)))

    values = [upper(i) for i in range(2*GRID)]
    assert max(map(abs, values)) <= scale+1
    table = np.array(values, dtype=dtype)

    def cosine(i):
        return table[(2*i) % (2*GRID)]

    def absolute(i):
        centered = (i+GRID//2) % GRID - GRID//2
        return table[centered % (2*GRID)]

    return cosine, absolute


def check_three():
    n, scale = GRID, 10**8
    assert n*100*(scale+1) < 2**62
    cosine, absolute = cosine_table(scale, np.int64)
    v, x = np.arange(n)[:, None], np.arange(n)[None, :]

    def peak(base, k):
        return max(int((base + 5*cosine(k*v+d)).max(axis=0).sum()) for d in range(n))

    first = peak(69*absolute(v-x) + 26*cosine(v), 2)
    second = peak(69*cosine(v) + 26*cosine(2*v+x), 4)
    assert (first, second) == (1551660005654, 1540726161507)
    upper1 = F(first, n*100*scale) + F(5*(69+2*26+10*5), 200*n*n)
    upper2 = F(second, n*100*scale) + F(5*(69+5*26+17*5), 100*n*n)
    assert upper1 < F('.808273') and upper2 < F('.802847')
    print("Three angles", float(upper1), float(upper2))


def check_five():
    n, scale = GRID, 10**6
    steps = (4, 6, 8)
    w = (631, 253, 62, 33, 21)
    assert sum(w) == 1000 and 1000*(scale+1) < 2**31
    assert n*1000*(scale+1) < 2**62
    cosine, absolute = cosine_table(scale, np.int32)
    v, x = np.arange(n)[:, None], np.arange(n)[None, :]
    base = w[0]*absolute(v-x) + w[1]*cosine(v)
    maxima = []
    for bits in product(range(2), repeat=3):
        costs = F(w[0], 2)+w[1]
        terms = []
        for i, (bit, step) in enumerate(zip(bits, steps)):
            k, weight = 2**(i+1), w[2+i]
            costs += weight*(k*k*(1+bit)+step*step)
            shifts = np.arange(0, n, step)[:, None, None]
            terms.append(weight*cosine(k*(v-bit*x)+shifts))
        best = max(int((base+b+c+terms[2]).max(axis=1).sum(axis=1, dtype=np.int64).max())
                   for b in terms[0] for c in terms[1])
        upper = F(best, n*1000*scale)+5*costs/(1000*n*n)
        assert upper < F('.788389')
        maxima.append((upper, bits, best))
    upper, bits, best = max(maxima)
    assert bits == (0, 0, 0) and best == 151208773335
    miss = F('.1671')
    for d, count in (('1.6', 4), ('2.5', 2), ('6', 1)):
        assert (F('1.001')/(F(d)*F('.999')))**count < miss
    final = F('.788389') + F('.211611')*miss
    assert final < F('.824')
    print("Five angles", float(upper), "with misses", float(final))


if __name__ == '__main__':
    check_pi()
    check_moments()
    check_three()
    check_five()
