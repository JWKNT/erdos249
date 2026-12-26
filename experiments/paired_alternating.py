"""Check alternating centered m-list sums on disjoint intervals.

Run python3 -B experiments/paired_alternating.py from the repository root.
No omitted V values enter the bounds.
"""
from fractions import Fraction as Q
from math import floor, gcd, prod

from paired_columns import output
from paired_disjoint import H, PI, value
from paired_power import PAIRS, a, check_partner

PRIMES = (2, 3, 5, 7)
ROUGH = (11, 13, 17, 19, 23, 29)
CASES = [(3666612, 5, 1, 24), (3579548, 5, 0, 140)]
TOP = 48


def center(x):
    return x - floor(x + Q(1, 2))


def avg(t):
    """Infinite weighted average of F_P(t+h) by its period."""
    v = 0
    for h in range(1, PI+1):
        f = PI
        for p in PRIMES:
            if (t+h) % p == 0:
                f -= f//p
        v = 2*v+f
    return Q(v, PI*((1 << PI)-1))


def harmonic(T, M):
    """Round each reciprocal up separately, even for nonsquarefree d."""
    unit = 1 << 32
    total = 0
    for u in range(1, PI):
        if gcd(u, PI) != 1:
            continue
        for d in range(u if u > 1 else 1+PI, T+1, PI):
            total += (1 + (d < 2*M))*((unit+d-1)//d)
    return Q(total, unit)


def thousandths(x):
    return (1000*x.numerator)//x.denominator


def verify(n, j, i, M):
    m, c, d, K = PAIRS[-1]
    X, G, U, N = 1 << (m-1), c-d, 1 << m, M
    g, t = G//3, 3*n-3+j
    assert m == 23 and 0 <= j <= 11 and i in (0, 1)
    assert G == 3*g and 0 < g <= X//40 and g % 4 == 0
    assert PI == prod(PRIMES) and 3*H == 2*PI and H % 4 == 0
    assert M % 2 == 0 and 852*X <= 1000*n <= 878*X
    check_partner(X, K, c, [d], 2*a(c)+a(c+1))

    starts = [i, i+1]+list(range(2*N, 2*(N+M)))
    intervals, labels = [], {}
    for ell in starts:
        x = n+ell*H
        assert x % 4 == 0 and 85*X <= 100*x <= 100*(x+8) <= 88*X
        for s in (0, 8):
            depth = K+3*(x+s)+2-d
            assert depth+3 <= d-1-K < c-1-K <= 2*depth+2
        b = 3*x-3+j
        intervals.extend([b, b+G])
        z = 0
        for h in range(1, m+1):
            z = 2*z+value(b+G+h)-value(b+h)
        labels[ell] = z
    intervals.sort()
    spacing = min(b-a for a, b in zip(intervals, intervals[1:]))
    assert spacing >= TOP
    T = intervals[-1]+TOP
    assert T+2 < 3*X
    assert prod(ROUGH[:-1]) <= T < prod(ROUGH)
    rho = 1-prod(Q(p-1, p) for p in ROUGH[:-1])
    F = avg(t+m)+avg(t+G+m)
    beta = 3*H*(avg(t+G)-avg(t))

    def diff(ell):
        return Q(labels[ell+1]-labels[ell], U)

    ref = diff(i)
    error = 2*Q(14*(1 << j), 1024*8**6)+4*Q(T+2, 1 << TOP)
    radius = abs(center(ref-beta))+Q(T, U)*F*rho+error
    assert radius < Q(1, 2)
    bound = Q(T, U)*F*harmonic(T, M)+M*error
    observed = sum((-1)**r*center(diff(2*r)-ref) for r in range(N, N+M))
    assert abs(observed) > bound
    print("n j i M intervals spacing T", n, j, i, M, len(intervals), spacing, T)
    print("radius ceil/1000, bound ceil/1000, observed, abs floor/1000",
          -thousandths(-radius), -thousandths(-bound), observed, thousandths(abs(observed)))

    def hit(ell):
        x = n+ell*H
        return next(((s, w, v) for s in range(9) for w in (-8, -2, 1, 2, 3)
                     if (v := output(m, x+s, g, w)) in (3, 4, 5)), None)

    hits = {ell: hit(ell) for ell in starts[2:]}
    count = sum(bool(hits[2*r] or hits[2*r+1]) for r in range(N, N+M))
    assert count > 0
    print("remote pairs with hits, first hitting pair's readings", count,
          next((r, hits[2*r], hits[2*r+1]) for r in range(N, N+M)
               if hits[2*r] or hits[2*r+1]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    for case in CASES:
        verify(*case)
