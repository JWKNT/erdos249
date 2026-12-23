"""Certify minimum column counts for the scalar ternary witnesses.

Run python3 -B experiments/minwidth.py from erdos249. See minwidth.md
for the finite-tail identity, exhaustive lattice enumeration and exact
two-state test. No floating point operations or nonstandard packages.
"""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from certificate import transform

PREC = 32
P, C = 13, 8  # slope P/C


def totients(limit):
    """Compute phi(n) by sum_{d|n} phi(d)=n, independently of scalar.py."""
    phi = list(range(limit+1))
    for d in range(1, limit//2+1):
        f = phi[d]
        for j in range(2*d, limit+1, d):
            phi[j] -= f
    return phi


def check_witness(k, y, a, pairing, cost):
    """Compute the weight on each a_i by a sliding window of signed digits."""
    if not y or any(type(s) is not int or abs(s) > 1 for s in y):
        raise ValueError('expected a nonempty ternary vector')
    f = sum(s*a[i] for i, s in enumerate(y))
    if not f % 2 or f != pairing:
        raise ValueError('missing or incorrect odd pairing')
    if sum(abs(s)*(2*k+5+i) for i, s in enumerate(y)) != cost:
        raise ValueError('incorrect cost')
    weight = total = 0
    for n, value in enumerate(a):
        total += weight*value
        if k <= n < k+len(y):
            weight -= y[n-k]
        weight >>= 1
        if n < len(y):
            weight += y[n] << (k-1)
    if total:
        raise ValueError('weighted sum is nonzero')


def finite_data(a, k, m):
    """Return Q, D and integer weights for m columns and m+k terms."""
    length = m+k
    D = 1 << (length-1)
    # The integer Q is the base-two value of a[0:length], most significant
    # term first. The remaining recurrence computes floor(2**PREC * s_i).
    Q = 0
    t = [0]*length
    for i in range(length):
        Q = (Q << 1)+a[i]
    for i in range(length-2, -1, -1):
        t[i] = ((a[i+1] << PREC)+t[i+1]) >> 1
    weights = [C*t[i+k]-P*t[i] for i in range(m)]
    return Q, D, weights


def rectangle(k, m, Q, D, radius):
    """Check a basis and bound both coordinates of every candidate point."""
    # Choose a basis by a fast Euclidean descent. Correctness only uses
    # the congruences and determinant verified below, not its quality.
    drop = max(1, (m+k)//2-k.bit_length())
    a, b, c, d = transform(D, Q % D, drop)
    x, y = a*D+b*(Q % D), c*D+d*(Q % D)
    if (x-b*Q) % D or (y-d*Q) % D or abs(b*y-d*x) != D:
        raise ArithmeticError('invalid lattice basis')
    h = (1 << m)-1
    i_max = (h*abs(y)+radius*abs(d))//D
    j_max = (h*abs(x)+radius*abs(b))//D
    for i in range(-i_max, i_max+1):
        for j in range(-j_max, j_max+1):
            u = i*b+j*d
            if 1 <= u <= h:
                r = i*x+j*y
                if abs(r) <= radius and (u*Q-r) & D:
                    # D is a power of two, so this tests the parity of
                    # the integer (u*Q-r)/D.
                    yield u, r


def maximum(u, weights, sign):
    """Maximum sum sign*y_i*weights[i] for this positive binary moment."""
    v0 = 0
    v1 = -2*sum(map(abs, weights))-1
    for b, value in zip(reversed(bin(u)[2:].zfill(len(weights))), weights):
        w = sign*value
        if b == '1':
            v0, v1 = v0+w, max(v0-w, v1)
        else:
            v0, v1 = max(v0, v1+w), v1-w
    return v0


def exclude(k, m, a):
    """Prove that no ternary witness exists on these m columns."""
    if k < 1 or m < 1 or len(a) < m+k:
        raise ValueError('invalid lower-bound dimensions')
    Q, D, weights = finite_data(a, k, m)
    T = ((C << k)-P) << PREC
    slack = (C+P)*m
    radius = (D*(sum(map(abs, weights))+slack))//T
    candidates = 0
    for u, r in rectangle(k, m, Q, D, radius):
        candidates += 1
        upper = maximum(u, weights, 1 if r >= 0 else -1)
        if T*abs(r) <= D*(upper+slack):
            raise ArithmeticError(
                f'lower bound inconclusive at k={k} m={m}, '
                f'moment bit length {u.bit_length()}')
    return candidates


def verify(path):
    row = json.loads(path.read_text())
    k, m = row['k'], row['m']
    if (type(k) is not int or k < 1 or path.stem != str(k)
            or row['B'] != k+3 or type(m) is not int or len(row['y']) != m):
        raise ValueError(f'invalid record in {path}')
    phi = totients(2*k+m+2)
    a = [v//2 for v in phi[k+3:]]
    check_witness(k, row['y'], a, row['pairing'], row['cost'])
    return k, m, exclude(k, m-1, a)


def self_test():
    """Cross-check both enumeration steps on small cases by brute force."""
    from itertools import product

    tested = 0
    for k in (1, 2, 4, 6, 10, 17, 22):
        for m in range(1, 9):
            a = [v//2 for v in totients(2*k+m+2)[k+3:]]
            Q, D, weights = finite_data(a, k, m)
            T = ((C << k)-P) << PREC
            slack = (P+C)*m
            radius = D*(sum(map(abs, weights))+slack)//T
            expected = set()
            for u in range(1, 1 << m):
                for p in range((u*Q-radius)//D-1, (u*Q+radius)//D+2):
                    if p % 2 and abs(u*Q-p*D) <= radius:
                        expected.add((u, u*Q-p*D))
            if set(rectangle(k, m, Q, D, radius)) != expected:
                raise ArithmeticError('rectangle enumeration error')
            maxima = {}
            for y in product((-1, 0, 1), repeat=m):
                tested += 1
                u = sum(s << i for i, s in enumerate(y))
                if u < 1:
                    continue
                z = sum(s*w for s, w in zip(y, weights))
                for sign in (-1, 1):
                    key = u, sign
                    maxima[key] = max(maxima.get(key, sign*z), sign*z)
                f = sum(s*x for s, x in zip(y, a))
                W = sum(s*(a[i+j] << (k-j)) for i, s in enumerate(y)
                        for j in range(1, k+1))
                if f % 2 and W == 0:
                    cost = sum(abs(s)*(2*k+5+i) for i, s in enumerate(y))
                    check_witness(k, y, a, f, cost)
                    if not any(v == u and T*abs(r) <= D*(slack+(z if r >= 0 else -z))
                               for v, r in expected):
                        raise ArithmeticError('necessary condition lost a witness')
            for (u, sign), value in maxima.items():
                if maximum(u, weights, sign) != value:
                    raise ArithmeticError('signed digit maximum error')
    print(f'Cross-checked {tested} small signed vectors.')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('k', type=int, nargs='*', help='depths (default all saved records)')
    ap.add_argument('--self-test', action='store_true',
                    help='also check small cases by exhaustive search')
    args = ap.parse_args()
    if args.self_test:
        self_test()
    folder = ROOT / 'scalar'
    depths = args.k or sorted(int(path.stem) for path in folder.glob('*.json'))
    if not depths:
        raise ValueError('no witnesses found')
    print('       K   minimum m   tested moments at m-1')
    for k in depths:
        _, m, count = verify(folder / f'{k}.json')
        print(f'{k:8d}  {m:10d}  {count:22d}', flush=True)


if __name__ == '__main__':
    main()
