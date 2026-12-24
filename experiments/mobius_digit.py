"""Exact short-window checks for mobius-digit.md. Run with python3 -B."""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import sys
from mersenne_square import totients
from mobius_square import mobius

sys.path.insert(0, str(Path(__file__).parent / "adjacent" / "returns"))
from partners import check_partner, a


def small_divisors(m, y):
    for d in range(1, min(y, isqrt(m))+1):
        q, r = divmod(m, d)
        if not r:
            yield d
            if d < q <= y:
                yield q


def code(m, y, mu, c):
    assert y < m <= y*y
    total = 0
    for d in small_divisors(m, y):
        r = m//d
        if mu[d] and r > y:
            total += mu[d]*(r-sum(c[b] for b in small_divisors(r, y)))
    return total


def inputs(y):
    mu, _ = mobius(y)
    c = totients(y)
    for m in range(3, y+1, 3):
        c[m] -= mu[m//3]
    return mu, c


def liouville(y, mu):
    lam = [0]*(y+1)
    for d in range(1, y+1):
        for j in range(1, isqrt(y//d)+1):
            lam[d*j*j] += mu[d]
    assert all(abs(v) == 1 for v in lam[1:])
    return lam


def lam_code(m, y, mu, lam):
    if m <= y:
        return lam[m]
    assert m <= y*y
    z = 0
    for d in small_divisors(m, y):
        q = m//d
        if mu[d] and q > y:
            z += mu[d]*(int(isqrt(q)**2 == q)
                        - sum(lam[a] for a in small_divisors(q, y)))
    return z


def masked(n, g, width, y, mu, lam):
    p = g & -g
    r = n % p
    t = 0
    # For each u at most one of the two arguments survives the mask.
    for u in range(n, n+width//3+1):
        v, sign = (u, -1) if (u-r) % (2*p) == 0 else (u+g, 1)
        if (v-r) % (2*p) == 0:
            t += (sign*lam_code((v-r)//(2*p), y, mu, lam)) << (width-3*(u-n))
    return t


def check_hyperbola():
    for y in [5, 8, 16, 29, 64]:
        mu, c = inputs(y)
        big_mu, full = inputs(y*y)
        lam = liouville(y, mu)
        big_lam = liouville(y*y, big_mu)
        for m in range(y+1, y*y+1):
            assert code(m, y, mu, c) == full[m]
            assert lam_code(m, y, mu, lam) == big_lam[m]


def scan(exponent, i, j, K, samples):
    X = 1 << exponent
    assert i > j and (i-j) % 3 == 0
    (levels,) = check_partner(X, K, i, [j], 2*a(i)+a(i+1))
    g = (i-j)//3
    assert 0 < 40*g <= X
    y = isqrt(3*X)+1
    mu, c = inputs(y)
    start = (85*X+99)//100
    stop = 88*X//100
    assert start+samples-1 <= stop
    width = exponent+7
    assert 32*(3*(stop+g)+width+2) < 1 << width
    phi = totients(y)
    lam = liouville(y, mu)
    # This independent sieve supplies just the answers for the first test.
    actual, _ = mobius(stop+g)
    lower = j-1-K
    upper = i-1-K
    assert K+5 <= lower < upper <= 2*K+2
    unit = 1 << width
    values, bases = [], []
    for u in (start, start+g):
        values.append([code(m, y, mu, c)
                       for m in range(3*u-2, 3*(u+samples-1)+width+1)])
        bases.append([code(m, y, mu, phi)
                      for m in range(3*u-2, 3*(u+samples-1)+width+1)])
    # Independent large-index checks at the left edge of each window.
    for ix, u in enumerate((start, start+g)):
        assert bases[ix][2] == 2*a(3*u)
        assert values[ix][2] == 2*a(3*u)-actual[u]
    miss = forbidden = rejects = 0
    example = None
    for l in range(samples):
        n = start+l
        depth = K+3*n+2-j
        assert depth+3 <= lower < upper <= 2*depth+2
        t = base = 0
        for m in range(3*l, 3*l+width+3):
            t = 2*t+values[1][m]-values[0][m]
            base = 2*base+bases[1][m]-bases[0][m]
        # Neither masked digit uses the answer sieve.
        z = masked(n, g, width, y, mu, lam)
        pair = [((base+sgn*z+unit//2)//unit) % 8 for sgn in (-1, 1)]
        rejects += any(u not in (1, 7) for u in pair)
        digit = ((t+unit//2)//unit) % 8
        need = (actual[n]-actual[n+g]) % 8
        miss += digit != need
        if digit in (3, 4, 5):
            forbidden += 1
            if example is None:
                example = n, digit, need, t % (8*unit)
    assert miss >= forbidden > 0 and rejects > 0
    n, digit, need, z = example
    print(f"2^{exponent} {i} {j} {K} levels={levels} g={g} side={y} "
          f"miss={miss}/{samples} forbidden={forbidden} masked={rejects} "
          f"first={n} digit={digit} target={need} phase={Fraction(z,unit)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the assertions.")
    check_hyperbola()
    scan(16, 168767, 168407, 65583, 128)
    scan(17, 323176, 315916, 131089, 128)
    scan(18, 675372, 656748, 262164, 128)
    scan(19, 1309013, 1296593, 524289, 128)
    scan(20, 2629796, 2617736, 1048581, 128)
    scan(21, 5241251, 5225243, 2097156, 128)
    scan(22, 10826222, 10822538, 4194314, 128)
