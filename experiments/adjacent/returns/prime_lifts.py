"""Exact finite checks for chen-prime-lifts.md.

Run python3 -B experiments/adjacent/returns/prime_lifts.py from the repo root.
The five pairs were found by grouping centers by 2*a(n)+a(n+1), filtering
for strict drops on four rows, then adding five of the gaps with signs.
"""
from fractions import Fraction
from math import gcd, prod

from vertical import a, check_pair, level, prefix, rounding


def weights(Q, primes):
    """Primitive integer coefficients in (6), checked by exact arithmetic."""
    r = len(primes)
    qlist = (1, *primes)
    assert r and tuple(sorted(set(primes))) == primes
    assert all(Q < p <= 2*Q and p % 4 == 3 and 2*a(p) == p-1 for p in primes)
    lam = {q: max(1, q-1) for q in qlist}
    t = {q: Fraction(1 << ((r-1)*q),
                     lam[q]*prod((1 << q)-(1 << j) for j in qlist if j != q))
         for q in qlist}
    # Check the displayed common denominator without constructing its product.
    # First remove the powers of two and the lambda factor, then cancel the
    # odd factors indexed by the absolute differences (at most two per index).
    common, prev = 1, None
    for i, q in enumerate(qlist):
        den = t[q].denominator
        common *= den // gcd(common, den)
        diffs = [abs(q-j) for j in qlist if j != q]
        assert all(diffs.count(d) <= 2 and d <= 2*Q for d in diffs)
        exponent = sum(min(q, j) for j in qlist if j != q)
        assert exponent <= 2*Q*r
        assert ((lam[q] << exponent)*prod((1 << d)-1 for d in diffs)) % den == 0
        val = level(abs(t[q].numerator))-level(den)
        assert val == (r-1)*q - exponent - (level(lam[q])-1)
        if i < 2:
            assert val == -1-i
        else:
            assert val == prev+(i-1)*(q-qlist[i-1])
        prev = val
    sign = 1 if t[1] > 0 else -1
    c = {q: sign*t[q].numerator*(common//t[q].denominator) for q in qlist}
    assert gcd(*c.values()) == 1 and c[1] % 4 == 2
    assert [q for q in qlist if c[q] % 2] == [primes[0]]
    assert max(abs(x).bit_length() for x in c.values()) <= 6*Q**2
    for h in range(r+1):
        total = sum((c[q]*lam[q]) << ((primes[-1]-q)*h) for q in qlist)
        assert (total == 0) == (h < r)
    f = [1]
    for p in primes:
        f = [x-(y << p) for x, y in zip([0]+f, f+[0])]
    assert sum(map(abs, f)).bit_length() <= Q**2
    for q in qlist:
        value = sum(x << (q*i) for i, x in enumerate(f))
        assert value == prod((1 << q)-(1 << p) for p in primes)
        assert (value == 0) == (q != 1)
    return c


def comparison(c, left, right, s, D):
    """Evaluate one signed difference with no query at any forbidden multiple."""
    r, k = len(c)-1, D//2
    holes = tuple(y+s+h for y in (left, right) for h in range(r))
    raw, error, count = 0, 0, 0
    for q, weight in c.items():
        assert k+q*(r-1) < D and all(gcd(q, t) == 1 for t in holes)
        for y, sign in ((left, -1), (right, 1)):
            start = q*(y+s)-k
            for i in range(D):
                index = start+i
                if i >= k and (i-k) % q == 0 and (i-k)//q < r:
                    assert index == q*(y+s+(i-k)//q)
                    continue
                assert all(index % t for t in holes)
                raw += (sign*weight*a(index)) << (D-1-i)
                count += 1
            # The omitted infinite remainder times 2^D is at most
            # (start+D+1)/2 by the first moment of the geometric series.
            error += abs(weight)*((start+D+2)//2)
    assert count == 2*len(c)*(D-r)
    return raw, error


def example():
    X, Q, D = 1300425, 16, 320
    primes = (19, 23, 31)
    c = weights(Q, primes)
    print("primitive weights", c)
    edges = ((3298598, 3280059), (3496444, 3476366), (3322596, 3269438),
             (3248522, 3186542), (3478859, 3431467))
    signs = (1, 1, -1, 1, -1)
    assert len({i for pair in edges for i in pair}) == 2*len(edges)
    vertices = [(28*X+9)//10]
    for (n, v), sign in zip(edges, signs):
        assert 241*X <= 100*v < 100*n <= 269*X
        vertices.append(vertices[-1]+sign*(n-v))
    assert vertices[-1]-vertices[0] == 47
    print("vertices", vertices)
    r = len(primes)
    for p in primes:
        assert all((x+t) % p for x in vertices for t in range(2*r+1))
        for x, y in zip(vertices, vertices[1:]):
            assert all(abs(p*u-f*v) > 20*Q*D for u, v in ((x, y), (y, x))
                       for f in range(1, 4*Q+1))
            assert (4*Q+1)*min(x, y) > p*max(x, y)+20*Q*D
    anchors = {}
    for q in c:
        anchors[q] = next(i for i in range((146*q*X+99)//100, 148*q*X//100+1)
                          if i % 4 == 3 and 2*a(i) == i-1
                          and all(a(i-q*(n-v)) % 2 == 0 for n, v in edges))
    print("anchors", anchors)
    unit = 1 << D
    observed = []
    for j, (n, v) in enumerate(edges):
        g = n-v
        left, right = sorted(vertices[j:j+2])
        assert right-left == g
        top = check_pair(n, v)
        b = top[1]
        near, error = rounding(n, v)
        assert near != 0 and near % 2 == 0 and 2*error < 1 << 112
        print("gap", g, "levels", top, "nearest", near)
        A = a(n)-a(v)
        pair_sum = 0
        for q, u in anchors.items():
            w = u-q*g
            K = q*n-1-u
            assert w+K+1 == q*v
            assert 64 <= K and K+q+4 <= w < u <= 2*K+2
            assert a(u) % 2 == 1 and a(w) % 2 == 0
            pair_sum += c[q]*(a(u)-a(w))
            for s in range(r+1):
                depth = q*(right+s)-D//2-1-u
                assert w+depth+1 == q*(left+s)-D//2
                assert depth+3 <= w < u <= 2*depth+2
            if q == 1:
                continue
            assert gcd(q, n*(n+1)*v*(v+1)) == 1
            drops = []
            for i in (0, 1):
                x, y = q*(n+i), q*(v+i)
                inc = a(x)-a(y)
                assert inc == (q-1)*A*(-2)**i
                before, after = level(prefix(x, y)), level(prefix(x+1, y+1))
                assert before > after == level(inc) == b+1+i
                drops.append((before, after))
            print("  prime", q, "drops", drops)
        assert pair_sum % 2
        bounds = []
        for s in range(r+1):
            raw, error = comparison(c, left, right, s, D)
            dist = min(raw % unit, (-raw) % unit)
            assert error << 200 < unit
            bounds.append(10**6*(dist-error)//unit)
        print("  distance lower bounds in millionths", bounds)
        observed.append(max(bounds))
    assert min(observed) > 100000


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    example()
    for Q in (32, 64, 128, 256, 512, 1024):
        primes = tuple(q for q in range(Q+3, 2*Q, 4) if 2*a(q) == q-1)
        c = weights(Q, primes)
        print("Q", Q, "r", len(primes), "max weight bits",
              max(abs(v).bit_length() for v in c.values()))
