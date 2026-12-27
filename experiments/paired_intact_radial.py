#!/usr/bin/env python3
"""Directed averaging certificate for paired-intact-radial.md."""

from fractions import Fraction as F
from math import comb, factorial

import paired_grid_sharp as grid


def verify_disk():
    # Taylor lower bound for 1 - |U - z|^2 as a polynomial in frequency squared.
    z = F(13, 100)
    c = [-F(2*(-1)**j, factorial(2*j+2)) for j in range(7)]
    c[0] += 1 - z*z
    for j in range(6):
        c[j] += 2*z*F((2**(2*j+1)-1)*(-1)**j, factorial(2*j+1))
    for a in (0, 3):
        shift = [
            3**j * sum(c[l]*comb(l, j)*a**(l-j) for l in range(j, 7))
            for j in range(7)
        ]
        for k in range(7):
            coeff = sum(shift[j]*F(comb(k, j), comb(6, j)) for j in range(k+1))
            grid.check(coeff > F(".00098"), ("disk", a, k, coeff))
    grid.check((1-z)**2 * 6 > 4, "outside the mesh")
    grid.check(1 - 2*F(".935") == z - 1, "odd branch")


def verify_bound():
    grid.verify_constants()
    # The bracket for J = (1 + p^2)/2 is proved in grid.verify_constants().
    lo, hi = F(".83498887"), F(".83498888")
    grid.check((1+lo*lo)/2 < F(".848603208"), "atom lower bracket")
    grid.check((1+hi*hi)/2 > F(".848603209"), "atom upper bracket")
    grid.check(3*lo*lo-2 > F(".0916"), "common rotation")
    k = lo / (F("1.013")*(1-lo))
    grid.check(k < hi / (F("1.013")*(1-hi)) < 5, "coefficient range")
    grid.check(F("1.226")*F("3.1415926536")**2/(4*grid.M**2) < F(".000739"),
               "triangle rounding")
    upper = F(".848603209") - (1-hi)**2*k*(F(".0065")-F(".000954"))
    grid.check(upper < F(".847849"), "mean bound")


if __name__ == "__main__":
    verify_disk()
    verify_bound()
    print("Disk and constants passed", flush=True)
    grid.verify_far(*grid.grid_bounds(grid.candidate(directed=True)), directed=True)
