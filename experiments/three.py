"""Certified peak heights for the three-column test and wider intervals.

Run with python-flint. See experiments/three.md for the certificate.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import sys
from flint import fmpz_mat as Mat

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from certificate import totients


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return (b*z-c*y, c*x-a*z, a*y-b*x)


def combine(i, b, j, c):
    return tuple(i*x+j*y for x, y in zip(b, c))


def triples(d, h, phi, shift=0):
    assert d >= 6 and 3 <= h <= d and shift in (0, 3)
    if shift == 0:
        assert d % 4 == 2 and phi[d+1] == d
    a = [v//2 for v in phi[d+shift:2*d+h+shift]]
    assert len(a) == d+h
    w = 0
    for v in a[1:d+1]:
        w = 2*w+v
    z = [(1, 0, 0)]
    for i in range(1, h):
        u, r, s = z[-1]
        z.append((2*u, 2*r+a[i], 2*s+a[d+i]))
    return a, w, z


def digits(u, c):
    return tuple(x-2*y for x, y in zip([u]+c, c+[0]))


def basis(a, w, z, d):
    """Return a basis of the rank-two image of all relations, plus lifts."""
    h = len(z)
    m = Mat([[a[i], a[d+i]] for i in range(1, h)])
    reduced, change = m.hnf(transform=True)
    assert reduced == change*m and abs(change.det()) == 1
    (r, s), (zero, t), *rest = [tuple(map(int, row)) for row in reduced.tolist()]
    assert zero == 0 and r*t % 2 and r > 0 and t > 0 and not any(map(any, rest))
    x, y, *kernel = [list(map(int, row)) for row in change.tolist()]
    g = gcd(t, w)
    v = (r << d)-s
    k = g//gcd(g, v)
    step = t//g
    start = (v*k//g*pow(w//g, -1, step)) % step

    def lift(u, j):
        l, rem = divmod(j*v-u*w, t)
        assert not rem
        return digits(u, list(combine(j, x, l, y)))

    lifts = [lift(step, 0), lift(start, k)]
    b, c = [[sum(x*y for x, y in zip(yvec, row)) for row in zip(*z)]
            for yvec in lifts]
    assert cross(b, c) != (0, 0, 0)
    assert all((u*w-(aa << d)+bb) == 0 for u, aa, bb in (b, c))
    rows = [digits(0, row) for row in kernel]
    if rows:
        lll, tr = Mat(rows).lll(transform=True)
        assert lll == tr*Mat(rows) and abs(tr.det()) == 1
        rows = [tuple(map(int, row)) for row in lll.tolist()]
        assert all(not any(dot(row, col) for col in zip(*z)) for row in rows)
    return Mat([b, c]), Mat(lifts), rows


def reduce_plane(b, lifts, z):
    """Gauss reduce with the metric of shortest real preimages."""
    m = Mat(z)
    gram3 = m.transpose()*m
    adj = Mat([[(x*gram3.det()).numerator for x in row]
               for row in gram3.inv().tolist()])
    assert adj*gram3 == Mat([[gram3.det() if i == j else 0 for i in range(3)]
                             for j in range(3)])
    gram = b*adj*b.transpose()
    red, tr = gram.lll(transform=True, rep="gram", gram="exact")
    assert abs(tr.det()) == 1 and tr*gram*tr.transpose() == red
    s, t, _, u = map(int, red.entries())
    while s > u or 2*abs(t) > s:
        if s > u:
            tr = Mat([[0, 1], [1, 0]])*tr
            s, u = u, s
        else:
            n = (2*t+s)//(2*s)
            tr = Mat([[1, 0], [-n, 1]])*tr
            u, t = u-2*n*t+n*n*s, t-n*s
    assert abs(tr.det()) == 1 and tr*gram*tr.transpose() == Mat([[s, t], [t, u]])
    return ([tuple(map(int, row)) for row in (tr*b).tolist()],
            [tuple(map(int, row)) for row in (tr*lifts).tolist()],
            (s, t, u, int(gram3.det())))


def parity(v, a, kind):
    u, aa, _ = v
    p = (u*a[0]+aa) % 2
    return p if kind == 'odd' else (u % 2 and not p)


def candidates(a, h, vs, gram, kind, extra):
    """Cover all candidates up to sign via the inverse quadratic form."""
    s, t, u, det = gram
    b, c = vs
    known = min(s*i*i+2*t*i*j+u*j*j for i, j in ((1,0), (0,1), (1,1), (-1,1))
                if parity(combine(i, b, j, c), a, kind))
    radius = isqrt((known-1)//det)+1+extra
    bound = h*radius*radius*det
    disc = s*u-t*t
    for j in range(isqrt(s*bound//disc)+1):
        reach = isqrt(s*bound-disc*j*j)
        lo, hi = -((reach+t*j)//s), (reach-t*j)//s
        if not j:
            lo = max(1, lo)
        for i in range(lo, hi+1):
            v = combine(i, b, j, c)
            if parity(v, a, kind):
                yield i, j, v


def one_parameter(y, row):
    """Exact minimum of max |y_i + k row_i| over integer k."""
    # The upper envelope of the 2h affine functions is convex.
    lines = [(sign*x, sign*v) for x, v in zip(y, row) for sign in (-1, 1)]
    choices = {0}
    for (x, v), (r, w) in combinations(lines, 2):
        if v != w:
            t = (r-x)//(v-w)
            choices.update((t, t+1))
    return min((max(map(abs, vec)), vec) for k in choices
               for vec in [combine(1, y, k, row)])


def check(y, a, d, kind):
    assert (sum(x*v for x, v in zip(y, a)) % 2 == (kind == 'odd'))
    assert kind == 'odd' or y[0] % 2
    v = 0
    for j in range(1, d+1):
        v = 2*v+dot(y, a[j:j+len(y)])
    assert v == 0


def planes(z):
    out = []
    for v, w in combinations(z, 2):
        n = cross(v, w)
        a, b, c = n
        width = sum(abs(a*u+b*r+c*s) for u, r, s in z)
        if width:
            out.append((n, width))
    return out


def gauge(v, faces):
    # Exact polytope norm, avoiding intermediate Fraction reductions.
    num, den = 0, 1
    x, y, z = v
    for (a, b, c), width in faces:
        r = abs(a*x+b*y+c*z)
        if r*den > num*width:
            num, den = r, width
    return Fraction(num, den)


def solve(d, h, phi, track=False, shift=0):
    a, w, z = triples(d, h, phi, shift)
    b, lifts, rows = basis(a, w, z, d)
    vs, ys, gram = reduce_plane(b, lifts, z)
    if h == 3:
        assert gram[0] == dot(ys[0], ys[0])*gram[3]
    result = {}
    faces = planes(z) if h > 4 else []
    # Every real lift is within twice_cover/2 of an integer one.
    twice_cover = max((sum(map(abs, col)) for col in zip(*rows)), default=0)
    extra = (twice_cover+1)//2 if h == 4 or track else 0
    for kind in ('odd', 'even'):
        best = None
        classes = []
        for i, j, v in candidates(a, h, vs, gram, kind, extra):
            if h <= 4:
                y = combine(i, ys[0], j, ys[1])
                if h == 4:
                    peak, y = one_parameter(y, rows[0])
                else:
                    peak = max(map(abs, y))
                item = (peak, peak, y)
            else:
                r = gauge(v, faces)
                low = (r.numerator+r.denominator-1)//r.denominator
                high = (2*r.numerator+twice_cover*r.denominator)//(2*r.denominator)
                item = (low, high, ())
            if track:
                classes.append((item[0], v if v[0] >= 0 else tuple(-x for x in v)))
            if best is None or item < best:
                best = item
        low, high, y = best
        if y:
            check(y, a, d, kind)
            assert max(map(abs, y)) == high
        result[kind] = best
        if track:
            result[kind+'_triples'] = [v for peak, v in classes if peak <= high]
    if h <= 4:
        cols = [u*w-(aa << d)+bb for u, aa, bb in z]
        result["g"] = gcd(*cols)
        result["index"] = (gcd(*(abs(dot(z[0], cross(x, y))) for x, y in combinations(z[1:], 2)))
                           //result["g"])
        assert abs(cross(*vs)[2]) == result["index"]
        result["v2"] = dot(cols, cols)
    if h == 4:
        result["k2"] = dot(rows[0], rows[0])
        result["kmax"] = max(map(abs, rows[0]))
    if h == 3:
        choices = []
        for i, j in combinations(range(3), 2):
            g = gcd(cols[i], cols[j])
            if (a[i]*(cols[j]//g)-a[j]*(cols[i]//g)) % 2:
                choices.append(max(cols[i], cols[j])//g)
        result["pair"] = min(choices)
        result["norm2"] = gram[0]//gram[3]
        assert result["pair"] >= result["odd"][0]
    return result


def scan(phi, limit):
    sample = []
    for p in range(7, limit+1, 4):
        if phi[p] != p-1:
            continue
        d = p-1
        stats = solve(d, 3, phi)
        four = solve(d, 4, phi)
        h3e3 = stats['odd'][0]*stats['even'][0]
        h4e4 = four['odd'][0]*four['even'][0]
        assert d << d <= 8*h3e3*stats['g']
        assert h3e3*stats['g'] <= 3*(d << d)
        ratio2 = Fraction((h3e3*stats['g'])**2*four['v2'],
                          (h4e4*four['g'])**2*stats['v2']*four['k2'])
        if four['kmax'] <= min(four['odd'][0], four['even'][0]):
            assert Fraction(1,400) <= ratio2 <= 49
        sample.append((d, stats, four))
    return sample


def main():
    limit = 4096
    phi = totients(2*limit+128)
    sample = scan(phi, limit)
    print('prime_limit count', limit, len(sample))
    print('last_d_with_shortest_norm_squared_at_most_3d^6',
          max(d for d, s, _ in sample if s['norm2'] <= 3*d**6))
    print('last_d_with_H3_above_2^(3d/4)',
          max((d for d, s, _ in sample if s["odd"][0]**4 > 1 << (3*d)), default="none"))
    print('last_d_with_H4_or_E4_smaller_than_kmax',
          max((d for d, s, f in sample if f['kmax'] > min(f['odd'][0], f['even'][0])),
              default="none"))
    print('d_min d_max count quantity min lower_median max')
    for start in [64,128,256,512,1024,2048]:
        selected = [(d, s, f) for d, s, f in sample if start <= d < 2*start]
        for label, data in (
                ('pair_bits-d', [s['pair'].bit_length()-d for d, s, f in selected]),
                ('H3_bits-d/2', [s['odd'][0].bit_length()-d//2 for d, s, f in selected]),
                ('H4_bits-d/2', [f['odd'][0].bit_length()-d//2 for d, s, f in selected]),
                ('H3_bits-H4_bits', [s['odd'][0].bit_length()-f['odd'][0].bit_length()
                                     for d, s, f in selected]),
                ('area_ratio_bits', [isqrt(s['v2']*f['k2']*f['g']**2//(f['v2']*s['g']**2)).bit_length()
                                     for d, s, f in selected])):
            data.sort()
            print(start, 2*start-1, len(data), label, data[0],
                  data[(len(data)-1)//2], data[-1])
    print('d h H_bits_lo H_bits_hi E_bits_lo E_bits_hi H_interval_length E_interval_length')
    for d in [102,262,522,1030,2062]:
        for h in [3,4,5,6,8,12,16,24,32,48,64]:
            stats = solve(d, h, phi)
            l, u, _ = stats['odd']
            a, b, _ = stats['even']
            print(d, h, l.bit_length(), u.bit_length(), a.bit_length(), b.bit_length(),
                  u-l, b-a, flush=True)


if __name__ == '__main__':
    main()
