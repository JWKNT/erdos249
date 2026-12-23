"""Find ternary odd witnesses for one binary-weighted cancellation.

Run from erdos249 with Python 3, e.g.
    python3 -B experiments/scalar.py 128 512 1024
Each output in experiments/scalar/K.json is checked using integer arithmetic.
This search is heuristic. It does not impose K separate zero pairings.
See minwidth.md for the construction and the independent width certificates.
"""
import argparse
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
from random import Random
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from certificate import numerator, totients, transform

PREC = 48


def moments(k, bits, Q, columns):
    """Small U>0 with 2*U*Q/2**bits very near an odd integer.

    Each row (c,d) of the Euclidean reduction represents c*D+d*Q.
    We want c odd and d>0. Look at convergents and nearby combinations.
    Return the binary moment U=d and the signed residual times 2**(K+PREC).
    """
    D = 1 << (bits-1)
    a, b, c, d = transform(D, Q, max(1, k-2*k.bit_length()-8))
    x, y = a*D+b*Q, c*D+d*Q
    found = {}
    while True:
        for j in range(-12, 13):
            v, r = b+j*d, x+j*y
            if v < 0:
                v, r = -v, -r
            if (a+j*c) & 1 and 0 < v.bit_length() <= columns:
                residual = (r << (k+PREC)) // D
                if 14*abs(residual) <= (k*k << PREC):
                    found[v] = residual
        if c & 1 and 0 < abs(d).bit_length() <= columns:
            residual = ((y if d > 0 else -y) << (k+PREC)) // D
            if 14*abs(residual) <= (k*k << PREC):
                found[abs(d)] = residual
        if not y or abs(d).bit_length() > columns+2:
            break
        t, r = divmod(x, y)
        x, y = y, r
        a, b, c, d = c, d, a-t*c, b-t*d
    return sorted(found.items())


def signed_digits(k, u, residual, tails, rng, trial):
    """A signed expansion of u. Keep the two correction targets small."""
    m = u.bit_length()
    y = [0]*m
    x, z = residual >> k, residual
    for i in range(m):
        if u & 1:
            v, w = tails[i], tails[i+k]
            if u == 1 or u == (1 << (m-i))-1:
                s = 1
            elif trial and rng.randrange(12) < min(trial, 3):
                s = rng.choice((-1, 1))
            else:
                s = 1 if v*x+w*z >= 0 else -1
            y[i] = s
            x -= s*v
            z -= s*w
            u -= s
        u >>= 1
    if u:
        raise ArithmeticError('short signed expansion overflow')
    return y, (x+(1 << (PREC-1))) >> PREC, (z+(1 << (PREC-1))) >> PREC


def boundary_digits(k, u, residual, tails):
    """Maximize the signed second coordinate near first coordinate zero.

    Write b_i for the bits of U. All signed expansions have digits
    b_i+t_{i-1}-2t_i with binary carries t_i, zero before and after the
    expansion. If b_i=t_{i-1} that bit forces t_i. Otherwise either is legal.
    Use two-state dynamic programming for a linear objective and vary its slope.
    """
    digits = [int(x) for x in reversed(bin(u)[2:])]
    m = len(digits)
    sign = 1 if residual >= 0 else -1
    scale = 1 << 15
    lo, hi = scale, 2*scale
    best = None
    while lo <= hi:
        slope = (lo+hi)//2
        v0, v1 = 0, -(1 << (PREC+100))
        back = bytearray(m)
        for i, b in enumerate(digits):
            price = sign*(scale*tails[i+k]-slope*tails[i])
            back[i] = v1+price > v0
            if b:
                v0, v1 = v0+price, max(v0-price, v1)
            else:
                v0, v1 = max(v0, v1+price), v1-price
        if v0 < scale*abs(residual) - (1 << (PREC+18)):
            return None
        y = [0]*m
        carry = sx = sz = 0
        for i in range(m-1, -1, -1):
            b = digits[i]
            prev = back[i] if b == carry else carry
            s = b+prev-2*carry
            y[i] = s
            sx += s*tails[i]
            sz += s*tails[i+k]
            carry = prev
        if best is None or abs(sx) < best[0]:
            best = abs(sx), y, sx, sz
        if sign*sx > 0:
            lo = slope+1
        else:
            hi = slope-1
    _, y, sx, sz = best
    return (y, ((residual >> k)-sx+(1 << (PREC-1))) >> PREC,
            (residual-sz+(1 << (PREC-1))) >> PREC)


def pairing(k, a, y):
    """Exact F0 and W. On shifting, W[i+1]=2W[i]-2**k a[i+1]+a[i+k+1]."""
    w = 0
    for j in range(1, k+1):
        w = 2*w + a[j]
    f = total = 0
    for i, s in enumerate(y):
        if s:
            f += s*a[i]
            total += s*w
        if i+1 < len(y):
            w = 2*w - (a[i+1] << k) + a[i+k+1]
    return f, total


def switches(y, a, k, rng):
    """Changing (s,t) to (-s,t+s) adds 2u-shift(u) with u_i=-s."""
    candidates = [i for i in range(len(y)-1) if y[i] and y[i+1] != y[i]]
    rng.shuffle(candidates)
    used = set()
    edges = []
    for i in candidates:
        if i not in used and i+1 not in used:
            used.add(i)
            used.add(i+1)
            edges.append((i, -y[i]*a[i+1], -y[i]*a[i+k+1]))
    return edges


def subsets(entries, depth):
    yield 0, 0, ()
    for i, u, v in entries:
        yield u, v, (i,)
    for (i, u, v), (j, w, r) in combinations(entries, 2):
        yield u+w, v+r, (i, j)
    if depth >= 3:
        for (i, u, v), (j, w, r), (h, c, d) in combinations(entries, 3):
            yield u+w+c, v+r+d, (i, j, h)


def repair(x, z, edges, rng, k, trial):
    """Match a target by a subset of switches."""
    chosen = set()
    if trial % 2:
        for i, u, v in edges:
            if rng.getrandbits(1):
                chosen.add(i)
                x -= u
                z -= v
    for _ in range(4):
        rng.shuffle(edges)
        changed = False
        for i, u, v in edges:
            if i in chosen:
                u, v = -u, -v
            if 2*(u*x + v*z) > u*u + v*v:
                chosen.symmetric_difference_update((i,))
                x -= u
                z -= v
                changed = True
        if not changed:
            break
    if not (x or z):
        return chosen
    if abs(x) + abs(z) > 12*k:
        return None

    # Search for two disjoint small subsets whose sums give the residual.
    flips = [(i, -u, -v) if i in chosen else (i, u, v)
             for i, u, v in edges]
    rng.shuffle(flips)
    size = min(len(flips)//2, 2*isqrt(k)+16)
    depth = 3 if size <= 92 else 2
    lookup = {(u, v): js for u, v, js in subsets(flips[:size], depth)}
    for u, v, js in subsets(flips[size:3*size+1], depth):
        ids = lookup.get((x-u, z-v))
        if ids is not None:
            return chosen.symmetric_difference(ids+js)
    return None


def search(k, columns, seed, trials, verbose=False):
    if k < 16 or columns < 1 or trials < 1:
        raise ValueError('need k>=16, positive column limit and trial count')
    B = k+3
    # Truncate the tails at a common right endpoint. Q/2**bits is
    # (a_B+s_B)/2 modulo 1 for the finite tail ending at len(a)-1.
    a = [v//2 for v in totients(B+columns+k+63)[B:]]
    bits = len(a)
    Q = numerator([0]+a) % (1 << bits)
    tails = [0]*bits
    for i in range(bits-2, -1, -1):
        tails[i] = ((a[i+1] << PREC) + tails[i+1]) >> 1
    rng = Random(seed)
    tried = 0
    for moment, residual in moments(k, bits, Q, columns):
        if verbose:
            print('candidate',k,moment.bit_length(),residual/(1 << PREC)/k**2,flush=True)
        boundary = None
        if 32*abs(residual) > (k*k << PREC):
            boundary = boundary_digits(k, moment, residual, tails)
            if boundary is None:
                continue
        for trial in range(trials):
            tried += 1
            if boundary is not None:
                y, x, z = boundary
            else:
                y, x, z = signed_digits(k, moment, residual, tails, rng, trial)
            edges = switches(y, a, k, rng)
            chosen = repair(x, z, edges, rng, k, trial)
            if chosen is None:
                continue
            # This adds 2**k F1(u)-F_{k+1}(u) to W and -F1(u) mod 2
            # to F0. The targets are x=F0-odd, z=W+2**k*x.
            for i in chosen:
                y[i], y[i+1] = -y[i], y[i+1]+y[i]
            while not y[-1]:
                y.pop()
            f, W = pairing(k, a, y)
            if not (f % 2 and W == 0 and max(map(abs, y)) == 1):
                raise ArithmeticError('failed exact witness check')
            cost = sum(abs(s)*(B+i+k+2) for i, s in enumerate(y))
            if verbose:
                print('attempts',tried,flush=True)
            return dict(k=k, B=B, m=len(y), pairing=f, cost=cost, y=y)
    raise RuntimeError(f'no scalar witness at depth {k} in {tried} attempts')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('k', type=int, nargs='+')
    ap.add_argument('--m', type=int, help='maximum column count (default K)')
    ap.add_argument('--seed', type=int, default=249)
    ap.add_argument('--trials', type=int, default=8)
    ap.add_argument('--verbose', action='store_true')
    args = ap.parse_args()
    out = ROOT / 'scalar'
    out.mkdir(exist_ok=True)
    for k in args.k:
        record = search(k, args.m or k, args.seed, args.trials, args.verbose)
        path = out / f'{k}.json'
        path.write_text(json.dumps(record)+'\n')
        print(f"K={k}  m={record['m']}  pairing={record['pairing']}  "
              f"cost={record['cost']}  nonzero={sum(map(abs,record['y']))}",
              flush=True)


if __name__ == '__main__':
    main()
