"""Integer and rational checks for paired-grid-adjacent.md."""

from fractions import Fraction as F
from math import factorial

import numpy as np


M = 32768
SCALE = 10**6
WEIGHTS = [(12 - j)**2 for j in range(12)]


def grid_values():
    """Upper bounds for 650 * SCALE * g(r/M), using pi > 3.141592653."""
    b = 10**9 * M
    denominator = factorial(16) * b**16
    cosine = []
    for r in range(M // 2 + 1):
        t = 2 * 3141592653 * r
        numerator = sum(
            (-1)**j * (factorial(16) // factorial(2*j))
            * t**(2*j) * b**(16-2*j)
            for j in range(9)
        )
        cosine.append((SCALE * numerator + denominator - 1) // denominator)
    cosine += cosine[-2:0:-1]
    values = [
        sum(w * cosine[(r << j) % M] for j, w in enumerate(WEIGHTS))
        for r in range(M)
    ]
    # The largest convolution uses eight summands, followed by a sum over M.
    assert 8 * M * max(map(abs, values)) < 2**63
    assert values[1:] == values[:0:-1]
    return np.array(values, dtype=np.int64)


def double_terms(values):
    """For even cyclic input v, max_r(v[r] + v[d-r]) is even in d."""
    twice = np.concatenate((values, values))
    half = np.array([
        np.max(values + twice[d:d+M]) for d in range(M // 2 + 1)
    ])
    return np.concatenate((half, half[-2:0:-1]))


def integral_bounds():
    """Apply the simultaneous rounding error to the exact grid numerators."""
    assert sum(WEIGHTS) == 650
    curvature = sum(w * 4**j for j, w in enumerate(WEIGHTS))
    assert curvature == 12427508
    values = grid_values()
    bounds = {}
    for n, expected in [(2, 21457398124380), (4, 64171556176092),
                        (8, 149547003627910)]:
        values = double_terms(values)
        total = int(values.sum())
        assert total == expected
        grid = F(total, M * SCALE * sum(WEIGHTS))
        error = F(n, 2) * F(22, 7*M)**2 * F(curvature, sum(WEIGHTS))
        bounds[n] = grid + error
        print("terms", n, "grid numerator", total, "integral upper bound", bounds[n])
    assert bounds[4] < F(301322, 100000)
    assert bounds[8] < F(702196, 100000)
    return bounds


def rho_bounds():
    """Use the atanh series at 1/3, then bound the alternating exponential."""
    terms = [F(2, (2*j + 1) * 3**(2*j + 1)) for j in range(13)]
    log_lower = sum(terms[:-1])
    log_upper = log_lower + F(9, 8) * terms[-1]
    low, high = F(834988, 10**6), F(834989, 10**6)
    z_low, z_high = 1 / (8 * log_upper), 1 / (8 * log_lower)
    assert 0 < z_low < z_high < 1
    assert low < sum((-z_high)**j / factorial(j) for j in range(10))
    assert high > sum((-z_low)**j / factorial(j) for j in range(9))
    return low, high


def main():
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    integral_bounds()
    lo, hi = rho_bounds()
    d4 = 1 - F(301322, 400000)
    d8 = 1 - F(702196, 800000)
    adjacent = (1 - hi**8) * (1 + hi**16) * d8
    regular = (1 - hi**4) * (1 + hi**8) * d4
    endpoint = (1 - hi**4 + lo**8 * (1 - hi**2)) * d4
    assert adjacent > F(9858, 100000)
    assert 1 - F(9857, 100000) < F(94944, 100000)**2
    assert regular > F(15673, 100000)
    assert endpoint > F(14442, 100000)
    assert 1 - F(14442, 100000) < F(925, 1000)**2
    print("All variance and modulus bounds verified.")


if __name__ == "__main__":
    main()
