"""Exact checks for paired-product-actual-full.md. Run with python3 -B.

The finite examples use smaller auxiliary primes and progression lengths.
They test the full sum at those lengths, without an asymptotic density claim.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, isqrt

from paired_power import PAIRS, a, check_partner, phi


def endpoints():
    # Coefficients of the formal products x(j+2rp) conjugate(x(j+(2r+1)p)).
    cases = 0
    for M in range(3, 129):
        for R in range(2, min(32, M-1)+1, 2):
            short, long = [0]*(M+R), [0]*(M+R)
            for r in range(R):
                short[r] += (-1)**r
                short[M+r] -= (-1)**(M+r)
            for r in range(M):
                long[r] += (-1)**r
                long[R+r] -= (-1)**r
            assert short == long
            assert sum(map(abs, long)) == 2*R
            cases += 1
    print("endpoint coefficient tests", cases)


def directions():
    # Test negative, small positive and far-end shifts, including mixed choices.
    M = (1 << 100)+1
    choices = (-3, -1, 1, 3, M-3, M, M+3)
    for shifts in product(choices, repeat=3):
        forms = [(i, l) for i, d in enumerate(shifts) for l in (1, 2*d, 2*d+1)]
        singles = [(i, l) for i, l in forms if l != 1]
        vectors = [(1, -1, -1, -1)]
        for i, l in singles:
            vectors.append((l, *(-int(i == r) for r in range(3))))
        assert len(vectors) == 7
        for c, v in enumerate(vectors):
            fixed = [(i, l) for i, l in forms if v[0]+l*v[i+1] == 0]
            assert fixed == ([(i, 1) for i in range(3)] if c == 0 else [singles[c-1]])

        # Expand the seven squares symbolically in the 14 independent shifts.
        # Each conjugation negates the sign. A nonexceptional q preserves all
        # nonzero coefficients of h_omega-h_0, so the last one is invertible.
        cube = [((), 1)]
        for L, *_ in vectors:
            assert L != 0
            cube = [(h+pair, sign*s) for h, sign in cube
                    for pair, s in (((L, 0), 1), ((0, L), -1))]
        assert len(cube) == 128 and sum(s for _, s in cube) == 0
        for h, sign in cube[1:]:
            assert sign == (-1)**sum(x != 0 for x in h[1::2])
            delta = [x-y for x, y in zip(h, cube[0][0]) if x != y]
            assert delta and abs(delta[-1]) in {abs(v[0]) for v in vectors}
    print("seven-direction tests", len(choices)**3)


def exponents():
    # Leading powers of D in millionths, ignoring the stated o(1) terms.
    unit, growth, degree = 10**6, 1, 6
    initial, height, limit = 20, 200, 4000
    assert 3*degree*growth < initial
    e, lengths = [initial], []
    for _ in range(3):
        lengths.append(2*(height+e[-1]))
        e.append(e[-1]+lengths[-1])
    assert e == [20, 460, 1780, 5740]
    assert max(lengths) == 3960 < limit < 4100
    vertices = 2**7
    assert degree > 5  # Exceptional-prime exponent degree/5 exceeds one.
    partition = vertices*degree*growth
    assert vertices*e[-1] == 734720 < unit-partition == 999232
    assert 2*(limit-height) == 7600 < 8000
    print("correlation exponents in millionths", e, "lengths", lengths)


m, upper, lower, K = PAIRS[-1]
X, G = 1 << (m-1), upper-lower
L, b = 16, 12  # m=23, P=2.3, so the only sieved prime is two.
UNIT, HALF = 1 << L, 1 << (L-1)


@lru_cache(None)
def value(u):
    total = 0
    for f in range(2, isqrt(u)+1):
        if u % f == 0:
            total += sum(phi(d) for d in {f, u//f} if (u//d) % 2)
    return total


def label(v):
    return sum((value(v+G+h)-value(v+h)) << (L-h) for h in range(1, L+1))


def sequence(v):
    # Independently evaluate both lists by the complete-sieve identity.
    def diff(h):
        def V(u):
            return (u-1 if u % 2 else u//2)-phi(u)
        return V(v+G+h)-V(v+h)

    z = [0, 0]
    for c in (0, 1):
        for h in range(1, L+1):
            z[c] = 2*z[c]+diff(h+c)
    assert z[1]-2*z[0] == diff(L+1)-UNIT*diff(1)
    return z


def cosine_bound(y, unit=UNIT):
    # unit^2 times a lower bound for cos(2 pi y/unit). On [0,1/4],
    # 1-20x^2 <= cos(2 pi x) <= 1-16x^2 by pi^2<10 and the chord
    # of sin(pi x) from 0 to 1/4. Reflect the second quadrant.
    d = min(y % unit, -y % unit)
    if 4*d <= unit:
        return unit**2-20*d*d
    return 16*(unit//2-d)**2-unit**2


def omitted_upper(s, p, N):
    top, unit = 48, 1 << 48

    def tail(v):
        assert v+G+top+2 < 3*X
        return sum((value(v+G+h)-value(v+h)) << (top-h)
                   for h in range(L+1, top+1))

    phases = []
    for r in range(N, 2*N):
        v = s+2*r*b*p
        phases.append(tail(v)-tail(v+b*p)+r*(unit//2))
    # The nearest of 32 directions is within 1/64 turn of the sum.
    # Bound every projection above by negating an opposite lower bound.
    best = max(sum(-cosine_bound(y-u+unit//2, unit) for y in phases)
               for u in range(0, unit, unit//32))
    norm = Fraction(best, unit**2-20*(unit//64)**2)
    # Each of two tails beyond top costs at most 3X/unit since 0 <= V(a) <= a.
    # The possible change in each unit complex number is at most 2 pi < 7
    # times the corresponding change in turns.
    return ceil(1000*(norm+Fraction(7*2*3*X*N, unit)))


def full_sums():
    assert m == 23 and G == 3684
    check_partner(X, K, upper, [lower], 2*a(upper)+a(upper+1))
    t, j = 10817108, 3
    assert 257*X <= 100*t <= 258*X
    bounds = []
    for p in (157, 179):
        H = b*p//3
        assert all(p % f for f in range(2, isqrt(p)+1))
        assert all((G+h) % p for h in range(-3*m, 3*m+1))
        z = [sequence(t+b*(j+i*p)) for i in range(2*(21+6))]
        for N, shift, c in product((20, 21), (0, 2, 4, 6), (0, 1)):
            s = t+b*(j-2*N*p+2*shift*p)+c
            n, offset = divmod(s+3, 12)
            n *= 4
            assert 852*X <= 1000*n <= 878*X
            assert offset == (11+c) % 12
            intervals, angles = [], []
            for ell in [0, 1, 2, *range(2*N, 4*N)]:
                x = n+ell*H
                assert x % 4 == 0 and 85*X <= 100*x and 100*(x+8) <= 88*X
                for delay in (0, 8):
                    depth = K+3*(x+delay)+2-lower
                    assert depth+3 <= lower-1-K < upper-1-K <= 2*depth+2
                v = 3*x-3+offset
                intervals.extend((v, v+G))
                if ell >= 2*N:
                    angles.append(label(v))
                    assert angles[-1] == z[2*shift+ell-2*N][c]
            intervals.sort()
            assert all(y-x >= m for x, y in zip(intervals, intervals[1:]))
            phases = []
            for r in range(N):
                # Embed each alternating sign as a half-turn.
                y = angles[2*r+1]-angles[2*r]+(N+r)*HALF
                i = 2*(shift+r)
                term = z[i][c]-z[i+1][c]+r*HALF
                assert (y+term-N*HALF) % UNIT == 0
                phases.append(y)
            best = max(sum(cosine_bound(y-u) for y in phases)
                       for u in range(0, UNIT, UNIT//32))
            bounds.append(1000*best//UNIT**2)
            if bounds[-1] >= 8000:
                omitted = omitted_upper(s, p, N)
                assert omitted == {20: 3290, 21: 2387}[N] < bounds[-1]
                print("p N=M n offset actual-lower/1000 omitted-upper/1000",
                      p, N, n, offset, bounds[-1], omitted)
    assert len(bounds) == 32 and min(bounds) == 201 and max(bounds) == 8712
    assert sum(x > 1000 for x in bounds) == 31
    print("full sums checked", len(bounds), "certified above one", 31)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    endpoints()
    directions()
    exponents()
    full_sums()
