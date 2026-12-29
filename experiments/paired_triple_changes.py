"""Integer/rational upper bounds used in paired-intact-triple-changes.md.

Run with Python 3 and NumPy. All displayed decimal outputs are diagnostic.
The tests use rational or integer comparisons.
"""

from fractions import Fraction as F
from math import ceil, factorial

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def arctan_sum(d, n):
    return sum(F((-1) ** j, (2*j+1)*d**(2*j+1)) for j in range(n+1))


PI_LO = F("3.14159265")
PI_HI = F("3.14160")
assert PI_LO < 16*arctan_sum(5, 15) - 4*arctan_sum(239, 14)
assert 16*arctan_sum(5, 14) - 4*arctan_sum(239, 15) < PI_HI
assert PI_HI**2 < 10

N = 192
SCALE = 10**7


def cosine_upper(k):
    t = 2*PI_LO*min(k, N-k)/N
    return ceil(SCALE * sum((-t*t)**j / factorial(2*j) for j in range(11)))


H, X, Y, Z, S = map(F, (".7693", ".818", ".9036", ".8532", ".780"))


def angular_estimates():
    # In the arrays a unit of height represents 1/(100*SCALE).
    c = np.array([cosine_upper(i) for i in range(N)], dtype=np.int64)
    assert max(abs(c)) <= SCALE+1 and 100*N*N*(SCALE+1) < 2**62
    grid = np.arange(N, dtype=np.int64)
    z, x, y = grid[:, None, None], grid[None, :, None], grid[None, None, :]
    pair = 56*c[z] + 29*c[(2*z+x) % N]
    joint = (pair + 15*c[(4*z+2*x+y) % N]).max(0)
    singleton = (pair + 15*c[(4*z+y) % N]).max(0)
    unit = 100*N*SCALE
    rounding = F(5, 100*N*N)
    error = rounding * (56+5*29+21*15)
    bounds = [
        F(int(joint.sum()), N*unit) + error,
        F(int(joint.sum(0).max()), unit) + error,
        F(int(joint.sum(1).max()), unit) + error,
        F(int(pair.max(0).sum()), unit) + F(".15") + rounding*(56+5*29),
        F(int(singleton.sum(0).max()), unit) + rounding*(56+5*29+17*15),
    ]
    print("Angular bounds", *map(float, bounds))
    for value, target in zip(bounds, (H, X, Y, Z, S)):
        assert value < target


def small_increments():
    p = 1/F("1.85")
    for i, j, k in [(1,1,1), (2,2,0), (1,1,2), (1,2,1), (2,1,1)]:
        r = i+j+k
        total = H + p**r*(1-H)
        for count, cap in zip((i,j,k), (X,Y,S if r == 3 else Z)):
            total += (1-p**count)*p**(r-count)*(cap-H)
        print("Class sizes", i, j, k, "bound", float(total))
        assert total < F(".83174")


def harmonic_estimates():
    # Use ln(8192) < 10.
    assert 2*PI_HI*(F(".28")+F(".15"))*11/8192 < F(".0037")
    assert F(".28")**2 + F(".15")**2 < F(".318")**2
    assert F(".318")**2 * 8*11 < 9
    assert F("2.01")/499/F(".995") < F(".0041")
    assert (1-F(".995")-F(1,499))/F(".995") > F(".003")
    assert F(".85")*F(".9959")*3*F("1.732")/(2*PI_HI) > F(".69")
    assert F("1.732")**2 < 3
    model = H + F(".0037") + 3*F(".0041")
    ratio = F(".0978") + F(".0163")/(1-F(".647"))
    full = (model + F(".47")*F(".003") + F(".30")*F(".0215")
            + (model+F(".15")-F(".69"))*ratio)
    assert full < F(".8285")
    line = H + (Y-H)/F("1.85")**2 + 2*F(".0037") + 3*F(".0041") + F(".003")
    assert line < F(".8313")
    print("All large", float(full), "one exceptional line", float(line))


def adaptive_estimates():
    gamma, p = F("1.521"), F(".1823")
    v = F(".56")*F(".209")
    assert F(".74")*v > F(".28")**2
    assert F(".29")*(v+F(".185")) > F(".28")**2
    assert F(".83498") - F(".44") - v > F(".2779")
    assert (F("5.13")-gamma)*p > F(".6575")
    assert F(".2779")-gamma*p-F(".0001") > F(".0005")


if __name__ == "__main__":
    angular_estimates()
    small_increments()
    harmonic_estimates()
    adaptive_estimates()
