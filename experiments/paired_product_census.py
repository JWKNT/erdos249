"""Exact all-start census for the finite even–odd discrepancy comparison.

Run python3 -B experiments/paired_product_census.py from the repository root.
"""
from fractions import Fraction as Q
from math import gcd, isqrt

from paired_band import interval_phi
from paired_product_models import (
    CASES, H, N, PI, SCALE, TOP, UNIT, PAIRS, a, check_partner,
    check_precision, components,
)

DEN = SCALE**3
RAD = 7*N*(DEN//10**8)+1
STEP = 6*H


def inputs():
    m, c, d, K = PAIRS[-1]
    X, G = 1 << (m-1), c-d
    check_partner(X, K, c, [d], 2*a(c)+a(c+1))
    assert G % 12 == 0 and 0 < G <= 3*X//40
    assert (H, PI, N, TOP) == (140, 210, 128, 60)
    first = 4*((852*X+3999)//4000)
    last = 4*(min(878*X//1000, 88*X//100-8-(4*N-1)*H)//4)
    size = 3*(last-first+4)
    assert (first, last, size) == (3573548, 3619436, 137676)
    # All 12 offsets are tested, so t=3*n-3+j is consecutive.
    for x in (first, last+(4*N-1)*H+8):
        depth = K+3*x+2-d
        assert depth+3 <= d-1-K < c-1-K <= 2*depth+2
    starts = sorted(3*H*i+g for i in range(2*N, 4*N) for g in (0, G))
    assert min(b-a for a, b in zip(starts, starts[1:])) >= TOP
    lo = 3*first-3+starts[0]+1
    hi = 3*last-3+11+starts[-1]+TOP
    assert hi+2 < 3*X
    check_precision(X)
    # Each of the three table entries costs < 2e-8 in complex norm.
    # Multiply as exact Gaussian integers before scaling by DEN.
    err = (1+Q(2, 10**8))**3-1+Q(7, 1 << 36)+Q(7*6*X, UNIT)
    assert err < Q(7, 10**8)

    v = interval_phi(lo, hi)
    for i, phi in enumerate(v):
        f = t = lo+i
        for p in (2, 3, 5, 7):
            if t % p == 0:
                f -= f//p
        v[i] = f-int(gcd(t, PI) == 1)-phi
        assert v[i] >= 0
    # One signed slot of D, evaluated at every possible physical input.
    y = [v[i+3*H+G]-v[i+3*H]-v[i+G]+v[i] for i in range(len(v)-3*H-G)]
    assert len(y) == size+(N-1)*STEP+TOP-1
    return first, size, y


def labels(y, length):
    # After length updates the discarded terms have integral phase.
    z, mask = 0, (1 << length)-1
    for i, slot in enumerate(y, 1):
        z = (2*z+slot) & mask
        if i >= length:
            yield z << (TOP-length)


def magnitudes(phases, size, tables):
    # Three 12-bit chunks leave an error of < 2^-36 turns.
    f = []
    for v in phases:
        x, y = 1, 0
        for shift, table in tables:
            s, t = table[(v >> shift) & 4095]
            x, y = x*s-y*t, y*s+x*t
        f.append((x, y))
    sums, mags = [], []
    for i in range(size):
        if i < STEP:
            x, y = 0, 0
            for r in range(N):
                u, v = f[i+r*STEP]
                x, y = x+(-1)**r*u, y+(-1)**r*v
        else:
            # N even, hence S(i)=f(i-STEP)-S(i-STEP)-f(i+(N-1)*STEP).
            a, b = f[i-STEP]
            s, t = sums[-STEP]
            u, v = f[i+(N-1)*STEP]
            x, y = a-s-u, b-t-v
        sums.append((x, y))
        mags.append(isqrt(x*x+y*y))
    return mags


def census():
    first, size, y = inputs()
    tables = [(k, [components(i << k) for i in range(4096)])
              for k in (TOP-12, TOP-24, TOP-36)]
    top = list(labels(y, TOP))
    # The worst loss from all 128 avoiding remote pairs, after removing
    # the common affine rotation, is strictly below 1/4 for j <= 11.
    assert Q(7*N*2*(1 << 11)*14, 1024*8**6) < Q(1, 4)
    for length in (16, 22, 23):
        actual = list(labels(y, length))[:len(top)]
        omitted = [v-w for v, w in zip(actual, top)]
        A, U = [magnitudes(phases, size, tables) for phases in (actual, omitted)]
        if length == 16:
            for n, j, av, uv in CASES:
                i = 3*(n-first)+j
                for v, goal in ((A[i], av), (U[i], uv)):
                    assert goal == 1000*(v-RAD)//DEN == 1000*(v+RAD)//DEN
        print("L starts", length, size)
        for name, vals in (("A", A), ("U", U)):
            bounds = [sum(max(v+s*RAD, 0)**2 for v in vals) for s in (-1, 1)]
            lo, hi = [b*10000//(size*DEN**2) for b in bounds]
            print(name, "mean square in units .0001", lo, hi+1)
        for k in (0, 2, 8):
            threshold = (2*k*DEN+DEN//4)+2*RAD
            above = sum(x-y > threshold for x, y in zip(A, U))
            below = sum(y-x > threshold for x, y in zip(A, U))
            print("forced pairs, lower counts A>U and A<U", k+1, above, below)
            if length == 16 and k == 2:
                assert min(above, below) > 35000


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    census()
