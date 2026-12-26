"""Verify the two-step congruence test for the finite strict pair at m=19.

Run python3 -B experiments/paired_mod_three.py from the repository root.
"""
from collections import Counter
from functools import lru_cache

from paired_columns import output
from paired_profiles import PAIRS, a, ceiling, check_partner, phi, residual, residue


def centered(x, modulus):
    return (x+modulus//2) % modulus-modulus//2


def check():
    m, center, partner, K = PAIRS[2]
    X, G, J = 1 << (m-1), center-partner, m-1
    g, D = G//3, G & -G
    assert G == 3*g and g % 4 == 0 and 0 < g <= X//40
    check_partner(X, K, center, [partner], 2*a(center)+a(center+1))
    start = 4*((85*X+399)//400)
    stop = 88*X//100-J-2-4
    mod = 1 << (J+3)
    directions = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]
    twelve, short, adaptive = Counter(), Counter(), Counter()
    survivors = []

    @lru_cache(None)
    def delta(t):
        assert t % D
        return residual(t+G)-residual(t)

    @lru_cache(None)
    def label(A, length):
        return centered(sum(delta(A-k) << k for k in range(length)),
                        1 << length)

    def step(A, length):
        r, s = label(A, length), label(A+2, length)
        d = 2*delta(A+1)+delta(A+2)
        k, rem = divmod(4*r+d-s, 1 << length)
        assert rem == 0 and abs(k) <= 2
        assert bool(k) == bool((s-r-d) % 3)
        return r, s, k

    def hit(n, size):
        return next((s, u, y) for s in range(size)
                    for u in (-8, -2, 1, 2, 3)
                    if (y := output(m, n+s, g, u)) in (3, 4, 5))

    for n in range(start, stop+1, 4):
        if any((3*n+h) % D == 0 for h in range(-2, J+13)):
            continue
        for t in (n, n+4+J+2):
            depth = K+3*t+2-partner
            assert depth+3 <= partner-1-K < center-1-K <= 2*depth+2
        A = 3*n+J
        pair = residue(n, J, G), residue(n+4, J, G)
        d = sum(delta(A+h) << (12-h) for h in range(1, 13))
        k, rem = divmod(4096*pair[0]+d-pair[1], mod)
        assert rem == 0
        twelve[bool(k)] += 1
        if k:
            hit(n, 4+J+3)

        # Test as many of the six shifts as possible without a unit offset.
        available = fixed = varying = 0
        first = None
        for j in range(0, 12, 2):
            for length in range(m+5, m+68):
                z = 3*n-3+j+length
                if any(t % D == 0 for t in range(z-length+1, z+3)):
                    break
                if length == m+5:
                    available += 1
                    fixed += bool(step(z, length)[2])
                if any(phi(t) % 3 for t in (z+1, z+2, z+G+1, z+G+2)):
                    continue
                r, s, digit = step(z, length)
                assert bool(digit) == (r % 3 != s % 3)
                if digit:
                    varying += 1
                    if first is None:
                        first = j, length, r % 3, s % 3
                break
        short[available, bool(fixed)] += 1
        adaptive[bool(varying)] += 1
        if fixed or varying:
            hit(n, 6)

        if all(sum(x*y for x, y in zip(pair, w)) <= ceiling(A, G, w)
               for w in directions[:4]):
            survivors.append((n, k, first, hit(n, 6)))

    assert twelve == {True: 980}
    assert short == {(5, False): 2, (5, True): 120, (6, True): 858}
    assert adaptive == {True: 953, False: 27}
    assert len(survivors) == 5 and all(row[2] for row in survivors)
    print("12-step detections", dict(twelve))
    print("fixed length (available, detected)", sorted(short.items()))
    print("zero input modulo three, varying length", dict(adaptive))
    print("n, 12-step quotient, (shift, length, colors), (delay, weight, output)")
    for row in survivors:
        print(*row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
