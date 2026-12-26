"""Certified even–odd discrepancies on two finite disjoint progressions.

Run python3 -B experiments/paired_product_models.py from the repository root.
The parameters are illustrative, as in experiments/paired_disjoint.py.
"""
from fractions import Fraction as Q
from math import factorial, isqrt

from paired_columns import output
from paired_disjoint import H, PI, N, value
from paired_power import PAIRS, a, check_partner

L, TOP = 16, 60
UNIT, SCALE = 1 << TOP, 10**12
PI0 = Q(31415926535, 10**10)
# Each bound is the floor in thousandths, certified below.
CASES = [(3607012, 1, 24239, 58), (3580272, 3, 979, 29584)]


def check_precision(X):
    # Machin's identity and the alternating series for arctan(1/p).
    def atan(p, r):
        return sum(Q((-1)**i, (2*i+1)*p**(2*i+1)) for i in range(r))

    assert PI0 < 16*atan(5, 10)-4*atan(239, 11)
    assert 16*atan(5, 11)-4*atan(239, 10) < PI0+Q(1, 10**10)
    # Center the dyadic phase before replacing pi by PI0. Each trig
    # component is 1-Lipschitz. The omitted argument beyond TOP costs
    # at most 2 * 3X / UNIT turns by the geometric tail of each Z.
    angle = Q(1, 10**10)+Q(7*6*X, UNIT)
    remainder = Q(22, 7)**20/factorial(20)
    assert angle+remainder+Q(10, SCALE) < Q(1, 10**8)


def components(v):
    """Degree 19 Taylor series for exp(i x), flooring each scaled term."""
    x = PI0*Q(2*((v+UNIT//2) % UNIT)-UNIT, UNIT)
    out = [0, 0]
    for k in range(20):
        term = (-1)**(k//2)*x**k/factorial(k)
        out[k % 2] += (term.numerator*SCALE)//term.denominator
    return out


def magnitude(phases):
    s, t = 0, 0
    for r, v in enumerate(phases, N):
        x, y = components(v)
        s += (-1)**r*x
        t += (-1)**r*y
    # Each component costs < 1e-8. Allow another unit for isqrt.
    rad = 2*len(phases)*(SCALE//10**8)+1
    mid = isqrt(s*s+t*t)
    lo, hi = (mid-rad)*1000//SCALE, (mid+rad)*1000//SCALE
    assert lo == hi
    return lo


def verify(n, j, lower_A, lower_U):
    m, c, d, K = PAIRS[-1]
    X, G = 1 << (m-1), c-d
    check_partner(X, K, c, [d], 2*a(c)+a(c+1))
    assert G % 12 == 0 and 0 < G <= 3*X//40
    assert (H, PI, N) == (140, 210, 128) and 3*H % PI == 0
    assert 852*X <= 1000*n <= 878*X and n % 4 == 0 and 0 <= j <= 11
    check_precision(X)
    intervals, labels, hits = [], {}, {}
    for ell in range(2*N, 4*N):
        x = n+H*ell
        assert x % 4 == 0 and 85*X <= 100*x and 100*(x+8) <= 88*X
        for h in (0, 8):
            depth = K+3*(x+h)+2-d
            assert depth+3 <= d-1-K < c-1-K <= 2*depth+2
        t = 3*x-3+j
        assert t+G+TOP+2 < 3*X
        intervals.extend([t, t+G])
        z = 0
        for h in range(1, TOP+1):
            z = 2*z+value(t+G+h)-value(t+h)
            if h in (L, TOP):
                labels[ell, h] = z << (TOP-h)
        hits[ell] = any(output(m, x+s, G//3, w) in (3, 4, 5)
                        for s in range(9) for w in (-8, -2, 1, 2, 3))
    intervals.sort()
    spacing = min(v-u for u, v in zip(intervals, intervals[1:]))
    assert spacing >= TOP
    act, omit = [], []
    for r in range(N, 2*N):
        def diff(h):
            return labels[2*r+1, h]-labels[2*r, h]
        act.append(diff(L))
        omit.append(diff(L)-diff(TOP))
    assert (magnitude(act), magnitude(omit)) == (lower_A, lower_U)
    # An avoiding pair contributes at most 2*pi*2*2^j*(14/1024)*8^-6
    # after rotating U by the affine phase common to the progression.
    loss = Q(7*N*2*(1 << j)*14, 1024*8**6)
    assert loss < Q(1, 1000)
    guaranteed = (abs(lower_A-lower_U)-2)//2000+1
    actual_hits = sum(hits[2*r] or hits[2*r+1] for r in range(N, 2*N))
    assert actual_hits >= guaranteed
    print("n j spacing A U (floor /1000) forced-pairs hit-pairs",
          n, j, spacing, lower_A, lower_U, guaranteed, actual_hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    for case in CASES:
        verify(*case)
