"""Exact finite checks for paired-slope-tail.md and paired-dyadic-slopes.md.

Run python3 -B experiments/paired_slope_tail.py from the repository root.
Only the Python standard library is needed. We use the small-scale
gap, cutoff and step from the 23-bit disjoint example. Both multislope
and double-step checks use a reduced remote row. The reciprocal case
uses a wider interval of inputs. For each sign we certify magnitude at
least X/8 for all ends from D=4 on and for the infinite tail. The
height and growth hypotheses of the asymptotic theorems are not tested.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, prod

X, M, GAP = 2**22, 23, 10_826_222 - 10_822_538
PI, STEP = 210, 420
D, END, J = 4, 20, 40
# For l = 1, 2, 3 these are the signed two-row minors for j = 1, 2.
# The corresponding (i,l,z) use slopes 1440/i. We have divided z by 2.
MINORS = ((15, 1, 4), (16, 1, -2), (10, 2, -2),
          (12, 2, 2), (8, 3, 1), (9, 3, -2))
RECIPROCAL = tuple((1440 // i, b, z) for i, b, z in MINORS)
SCAN = ((1, 0, 2), (1, 1, -1), (1, 3, 1))
DOUBLE = ((2, 0, 1), (2, 2, -1), (2, 4, 1))


def prime_list(limit):
    sieve = bytearray([1]) * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes(1 + (limit-p*p)//p)
    return tuple(p for p in range(2, limit+1) if sieve[p])


PRIMES = prime_list(220_000)


def factors(n):
    assert 0 < n < PRIMES[-1]**2
    for p in PRIMES:
        if p*p > n:
            break
        if n % p == 0:
            n //= p
            e = 1
            while n % p == 0:
                n //= p
                e += 1
            yield p, e
    if n > 1:
        yield n, 1


@lru_cache(None)
def phi(n):
    return prod((p-1)*p**(e-1) for p, e in factors(n))


@lru_cache(None)
def proper(n):
    """Use actual proper divisors first, then independently check the identity."""
    assert n > 1
    divs = [1]
    for p, e in factors(n):
        divs = [u*p**a for u in divs for a in range(e+1)]
    total = sum(phi(u) for u in divs if 1 < u < n and gcd(n//u, PI) == 1)
    smooth = n
    for p in (2, 3, 5, 7):
        if n % p == 0:
            smooth -= smooth // p
    assert total + phi(n) == smooth - int(gcd(n, PI) == 1)
    return total


def corners(row, ref):
    jump = (2*row-ref)*STEP
    return tuple((a*GAP + b*STEP + c*jump, (-1)**(3-a-b-c))
                 for a, b, c in product((0, 1), repeat=3))


def slot(n, cols, cube, j):
    v = tot = 0
    for s, b, w in cols:
        for a, sign in cube:
            x = s*(n+a)+b+j
            assert X <= x <= 4*X
            v += w*sign*proper(x)
            tot += w*sign*phi(x)
    assert v == -tot
    return v


def grouped(n0, cols, cube):
    """Collect the signed weights for the negative totient expression."""
    weights = Counter()
    for s, b, w in cols:
        for a, sign in cube:
            for j in range(1, D+1):
                k = b+j
                ell = gcd(s, k)
                ratio = a + F(k, s)
                v, u = ratio.denominator, ratio.numerator
                assert s == v*ell and s*a+k == u*ell and ell <= 2*D
                x = v*n0 + u
                c = F(phi(ell))
                for p, _ in factors(gcd(ell, x)):
                    c *= F(p, p-1)
                assert c.denominator == 1 and 1 <= c <= ell
                for n in (n0, n0 + (J-1)*PI):
                    assert c*phi(v*n+u) == phi(s*(n+a)+k)
                weights[ratio] -= sign*w*c/(1 << j)
    assert any(theta <= 2*D and value.denominator > 1
               for theta, value in weights.items())
    return weights


def projection(n0, cols, weights):
    """Verify determinants, local main terms and the isolated root exactly.

    The normalized mean factor is M times zeta(2). The small sample need
    not meet the isolating residue. We check the main-term algebra only.
    """
    forms = {theta: (PI*theta.denominator,
                     n0*theta.denominator + theta.numerator)
             for theta in weights}
    chosen = max(forms, key=lambda u: abs(weights[u])*forms[u][1])
    dets = {}
    for u, v in combinations(forms, 2):
        a, b = forms[u]
        c, d = forms[v]
        det = a*d-b*c
        assert det and det == PI*u.denominator*v.denominator*(v-u)
        if chosen in (u, v):
            dets[v if chosen == u else u] = det if chosen == u else -det
    bound = M*M*8*len(cols)*D
    q = next(p for p in PRIMES if bound <= p <= 2*bound
             and all(a % p for a, _ in forms.values())
             and all(d % p for d in dets.values()))
    slope, intercept = forms[chosen]
    z = (-intercept * pow(slope, -1, q)) % q
    terms = {}
    conditional = F()
    for theta, (a, b) in forms.items():
        hit = (a*z+b) % q == 0
        assert hit == (theta == chosen)
        assert (slope*(a*z+b) - dets.get(theta, 0)) % q == 0
        main = weights[theta] * (b + F((J-1)*a, 2))
        for p, _ in factors(a):
            main *= F(p*(p-int(b % p == 0)), p*p-1)
        terms[theta] = main
        conditional += main * F(q*(q-int(hit)), q*q-1)
    assert sum(terms.values()) == 0
    assert conditional == -terms[chosen]*F(q, q*q-1) != 0
    return q, z, chosen


def telescope(n, row, ref, cols, j):
    """Independently sum the remote and reference endpoints of each label."""
    def z(w, i):
        a = w + i*STEP + M + j
        return proper(a+GAP) - proper(a)

    answer = 0
    for s, b, weight in cols:
        for a, u, v in product(range(s), repeat=3):
            w = n*s+b-M-ref*STEP+a*GAP+u*STEP+v*(2*row-ref)*STEP
            assert 258*X <= 100*w <= 260*X
            answer += weight*(z(w, 2*row+1)-z(w, 2*row)
                              -z(w, ref+1)+z(w, ref))
    return answer


def signs(name, cols, n0, row, ref):
    cube = corners(row, ref)
    weights = grouped(n0, cols, cube)
    q, z, chosen = projection(n0, cols, weights)
    if cols == RECIPROCAL:
        for a, _ in cube:
            for v in (30, 32, 36, 40, 45):
                theta = a + F(v, 1440)
                assert theta in weights and weights[theta] == 0
    counts = Counter()
    examples = {}
    for t in range(J):
        n = n0+PI*t
        numer = 0
        ends = []
        for j in range(1, END+1):
            value = slot(n, cols, cube, j)
            if cols != RECIPROCAL:
                assert 2588*X <= 1000*n*cols[0][0] <= 2592*X
                assert value == telescope(n, row, ref, cols, j)
            elif j <= 2:
                assert value == 0
            numer = 2*numer + value
            if j == D:
                combined = sum(c*phi(theta.denominator*n+theta.numerator)
                               for theta, c in weights.items())
                assert combined == F(numer, 1 << D)
            if j >= D:
                ends.append(numer << (END-j))
        # In units of 2^(-END), the entire uncomputed tail is bounded
        # by the geometric sum of the input sizes using 0 <= V(x) <= x.
        error = sum(abs(w)*(s*(n+a)+b+END+2)
                    for s, b, w in cols for a, _ in cube)
        for sign in (1, -1):
            lower = min(min(sign*x for x in ends), sign*numer-error)
            if 8*lower >= X << END:
                counts[sign] += 1
                examples.setdefault(sign, (n, lower))
    assert counts[1] >= 3 and counts[-1] >= 3
    print(name, "ref", ref, "forms", len(weights), "nonzero",
          sum(bool(x) for x in weights.values()), "ratio q z", chosen, q, z,
          "all-length signs >= X/8 (+,-)", counts[1], counts[-1])
    for sign in (1, -1):
        print("  n, certified numerator over 2^20", *examples[sign])


def two(k):
    return F(2)**k


def norm(x):
    return abs(x-round(x))


def valuations(x):
    assert x > 0
    v = dict(factors(x.numerator))
    for p, e in factors(x.denominator):
        v[p] = -e
    return v


def rank(labels):
    basis = {}
    for x in labels:
        row = {p: F(a) for p, a in valuations(x).items()}
        while row:
            p = max(row)
            if p not in basis:
                basis[p] = {q: b/row[p] for q, b in row.items()}
                break
            coefficient = row[p]
            for q, b in basis[p].items():
                row[q] = row.get(q, 0) - b*coefficient
                if not row[q]:
                    del row[q]
    return len(basis)


def floor_log2(x):
    assert x > 0
    k = x.numerator.bit_length() - x.denominator.bit_length()
    return k if x >= two(k) else k-1


def dyadic():
    # D = d*min(epsilon,delta)/4 for epsilon=1/2, delta=1/8.
    d, length = 512, 16
    slopes = {F(2, 3): ((-6, 2),), F(1): ((-5, -1),),
              F(14, 11): ((-10, 2),), F(21, 11): ((-11, -1),),
              F(7, 11): ((-3, 2), (-2, -1)), F(13, 17): ((0, 3),)}
    lo = min(b for cols in slopes.values() for b, w in cols)
    hi = max(b for cols in slopes.values() for b, w in cols)
    moments = {s: sum(two(b)*w for b, w in cols)
               for s, cols in slopes.items()}
    assert moments[F(7, 11)] == 0
    direct = Counter()
    expanded = Counter()
    for s, cols in slopes.items():
        for b, w in cols:
            for j in range(1, d+1):
                k = b+j
                if k:
                    direct[k/s] += F(w*phi(abs(k)), 1 << j)
        for k in range(lo+1, hi+d+1):
            if k and moments[s]:
                expanded[k/s] += moments[s]*phi(abs(k))*two(-k)
    error = (hi-lo+d)*3*d**2*two(-d)
    for r in direct.keys() | expanded.keys():
        assert norm(direct[r] - expanded[r]) <= error
    exceptional = sorted({abs(r) for r, w in direct.items()
                          if norm(w) > two(-d//8)})

    def endpoint(s, sign):
        x = abs(moments[s])
        return floor_log2(x) if sign == 1 else valuations(x).get(2, 0)

    def defect(s, b):
        return F(b*b-sum(q*q*a for q, a in valuations(s).items()), 2*length**2)

    root = max((defect(s, endpoint(s, sign)), s)
               for s, x in moments.items() if x for sign in (1, -1))[1]
    bare = rank(exceptional)
    scaled = rank(root*x for x in exceptional)
    assert abs(bare-scaled) <= 1
    # These two deliberately cancelled labels have nonintegral tested
    # terms. Check both directed steps and the exact defect in each sign.
    exchanges = 0
    for r in (F(3), F(-11, 7)):
        assert direct[r] == expanded[r] == 0
        sign = 1 if r > 0 else -1
        vertices = []
        for s, moment in moments.items():
            if not moment or (r*s).denominator != 1:
                continue
            k = int(r*s)
            b = endpoint(s, sign)
            j = k-b
            assert abs(k) in (2, 3) and 2 <= j <= 14
            assert 0 < abs(moment*phi(abs(k))*two(-k)) < F(1, 4)
            vertices.append((s, b, j, k))
        assert len(vertices) == 2
        for s, b, j, k in vertices:
            sp, bp, jp, kp = next(v for v in vertices if v[0] != s)
            assert sp/s == F(abs(kp), abs(k))
            assert sign*(jp-j) <= 1
            loss = F((bp+j)**2-sum(q*q*a for q, a in factors(abs(kp))),
                     2*length**2)
            assert defect(sp, bp)-defect(s, b) == F(j*(b-bp), length**2)+loss
            exchanges += 1
    print("dyadic labels exceptional ranks root directed", len(direct),
          len(exceptional), bare, scaled, root, exchanges)


def check():
    assert X.bit_length() == M and GAP == 3684
    assert PI == prod(p for p in PRIMES if p <= 2*D)
    assert STEP % PI == 0 and STEP % 12 == 0
    for j in (1, 2):
        row = Counter()
        for i, b, w in MINORS:
            assert 1440 % (i*(b+j)) == 0
            row[i*(b+j)] += w*phi(b+j)
        assert not any(row.values())
    for ref in (0, 1):
        signs("scan", SCAN, (2588*X+999)//1000, 128, ref)
        signs("double", DOUBLE, (2588*X+1999)//2000, 2, ref)
        signs("reciprocal", RECIPROCAL, 60006, 2, ref)
    dyadic()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
