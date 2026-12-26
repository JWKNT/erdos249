"""Small path constants for paired-grid-paths.md. Uses NumPy and integer arithmetic."""
from fractions import Fraction as F
import numpy as np
from math import factorial
from paired_grid_adjacent import rho_bounds


M, SCALE = 131072, 10**6
WEIGHTS = (145310, 170212, 170810, 145303, 123775, 85463, 59291, 36021,
           22181, 13323, 7650, 4050, 1938, 984, 517, 181)


def grid_values():
    """Upper cosine grid as in paired_grid_adjacent, with sixteen time weights."""
    b = 10**9 * M
    den = factorial(16)*b**16
    cosines = []
    for r in range(M//2 + 1):
        t = 2*3141592653*r
        num = sum((-1)**j*(factorial(16)//factorial(2*j))*t**(2*j)*b**(16-2*j)
                  for j in range(9))
        cosines.append((SCALE*num + den - 1)//den)
    cosines += cosines[-2:0:-1]
    g = [sum(w*cosines[(r << j) % M] for j, w in enumerate(WEIGHTS)) for r in range(M)]
    assert sum(WEIGHTS) == 987009
    assert 5*M*max(map(abs, g)) < 2**63
    assert g[1:] == g[:0:-1]
    return np.array(g, dtype=np.int64)


def excesses():
    g = grid_values()
    twice = np.concatenate((g, g))
    values = g
    curvature = sum(w * 4**j for j, w in enumerate(WEIGHTS))
    for s in range(2, 6):
        # Convolve with g. Both inputs are even so a half grid suffices.
        half = np.array([
            np.max(values + twice[d:d+M]) for d in range(M//2 + 1)
        ])
        values = np.concatenate((half, half[-2:0:-1]))
        total = int(values.sum())
        grid = F(total, M * SCALE * sum(WEIGHTS))
        error = F(s, 2) * F(22, 7*M)**2 * F(curvature, sum(WEIGHTS))
        yield s, total, grid + error - (s-1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    p = rho_bounds()[1]
    rows = {
        2: (130149735490576578, ".006303", ".849472"),
        3: (259680735666991052, ".007688", ".861791"),
        4: (389092166641971258, ".008149", ".872572"),
        5: (518485372903561822, ".008469", ".882184"),
    }
    for s, total, eps in excesses():
        num, bound, target = rows[s]
        assert total == num and eps < F(bound)
        loss = (1-p**s) * (1-F(bound))
        if s == 2:
            # Among the admissible powers, two gives the largest correction.
            loss = 1-p*p-2*p*(1-p)*F(bound)
        result = 1-loss/s
        assert result < F(target)
        print(s, total, "upper bound", result, "<", target)
