"""Exact structural checks for paired-divisor-family.md.

Use the strict pair, H and N of paired-disjoint.md section 6. Test both the
original cutoff 23/10 and the finite cutoff 7, with illustrative prime bands,
slot 11 and finite lengths 16, 23. These checks concern arithmetic identities
and the ideal mask space. They do not estimate conditional TV on a scan.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, prod
from paired_power import PAIRS, a, check_partner, phi

M, CENTER, PARTNER, DEPTH = PAIRS[-1]
X, G, H, N = 1 << (M - 1), CENTER - PARTNER, 140, 128
J, TOP, Q = 11, 160, 6
UNIT, GRID = 1 << TOP, 1 << Q
PRIMES = tuple(p for p in range(2, isqrt(4*X) + 1)
               if all(p % d for d in range(2, isqrt(p) + 1)))
# n, lower cutoff, upper cutoff, exposed primes above the upper cutoff
SITES = ((10834967, 10, 17, (4457,)),
         (10876294, 10, 17, (2237,)),
         (10837619, 11, 17, (19, 29, 89)))
counts = Counter()


@lru_cache(None)
def factors(n):
    assert 1 <= n <= 4*X
    out = []
    for p in PRIMES:
        if p*p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        out.append(n)
    return tuple(out)


def divisors(n):
    out = [1]
    for p, e in Counter(factors(n)).items():
        out = [d*p**k for d in out for k in range(e+1)]
    return sorted(out)


def affine(n, pi):
    v = n
    for p in set(factors(pi)):
        if n % p == 0:
            v -= v // p
    return v


@lru_cache(None)
def terms(n, pi):
    # Enumerate the literal proper indices, independent of the affine identity.
    result = {d: phi(d) for d in divisors(n) if 1 < d < n and gcd(n//d, pi) == 1}
    assert sum(result.values()) + phi(n) == affine(n, pi) - int(gcd(n, pi) == 1)
    return result


def geometry():
    assert (M, G, X) == (23, 3684, 1 << 22)
    levels, = check_partner(X, DEPTH, CENTER, [PARTNER], 2*a(CENTER)+a(CENTER+1))
    left, right = CENTER-1-DEPTH, PARTNER-1-DEPTH
    assert (a(left)-a(right)) % 2 == 1 and G % 12 == 0
    offsets = sorted(3*H*k + v*G for k in (0, 1, 2, *range(2*N, 4*N))
                     for v in (0, 1))
    assert len(offsets) == 518 and min(y-x for x, y in zip(offsets, offsets[1:])) == 96
    assert 96 > 2*M and H % 4 == 0 and 3*H % 210 == 0
    print("odd positions", (left, -right), "return levels", levels, "spacing", 96)


def rows(ref, length):
    return [(3*H*(idx+u)+v*G, sign*(-1)**(u+v), k)
            for idx, sign, k in ((2*N, 1, length), (ref, -1, M))
            for u, v in product(range(2), repeat=2)]


def scan_start(n, offset, ref):
    t = n-offset-J
    n0, shift = divmod(t+3, 12)
    n0 *= 4
    assert t == 3*n0-3+shift and 852*X <= 1000*n0 <= 878*X
    for ell in (2*N, 2*N+1, ref, ref+1):
        x = n0+ell*H
        assert x % 4 == 0 and 85*X <= 100*x and 100*(x+8) <= 88*X
        for time in (x, x+8):
            k = DEPTH+3*time+2-PARTNER
            assert k+3 <= PARTNER-1-DEPTH < CENTER-1-DEPTH <= 2*k+2
    return t


def band(n, low, high, exposed):
    ps = factors(n)
    assert tuple(p for p in ps if p > high) == exposed
    assert len(set(exposed)) == len(exposed)
    b = prod(p for p in ps if low < p <= high)
    assert len(factors(b)) == len(set(factors(b)))
    return n//prod(exposed), b


def coefficient(site, pi, u, height):
    n, low, high, exposed = site
    co, b = band(*site)
    ds = [u*d for d in divisors(b) if d > 1]
    assert gcd(u, b) == 1 and all(n//d in terms(n, pi) for d in ds)
    assert all(phi(co//d)*phi(d) == phi(co) for d in ds)
    # Coefficient of product(p_i - 1) and the affine part of V.
    values = [sum(terms(n, pi).values())] + [phi(n//d) for d in ds]
    weights = [-phi(co)] + [phi(co//d) for d in ds]
    linear = affine(co, pi)*prod(exposed)-int(gcd(co, pi) == 1)
    nonlinear = prod(p-1 for p in exposed)
    assert values == [linear+weights[0]*nonlinear] + [v*nonlinear for v in weights[1:]]
    assert sum(map(abs, weights)) <= co
    # Both signs sigma run over this same box by c_d -> -c_d for d > 1.
    # Large box uses the entire verified superincreasing range.
    if height == 16:
        total = 0
        for w in sorted(map(abs, weights)):
            assert w > height*total
            total += w
        counts["dominance vectors"] += (2*height+1)**len(weights)-1
        box = (-height, -1, 0, 1, height)
    else:
        box = range(-height, height+1)
    for c in product(box, repeat=len(weights)):
        if not any(c):
            continue
        C = sum(x*y for x, y in zip(c, weights))
        assert 0 < abs(C) <= height*co
        exact = sum(x*y for x, y in zip(c, values))
        assert exact == c[0]*linear + C*nonlinear
        for h in (1, -7, 2**80+1):
            assert gcd(h*C, 1 << J) == gcd(C, 1 << J)
        counts["direct vectors"] += 1


def masked(site, pi, length, ref, index):
    n = site[0]
    _, b = band(*site)
    ds = divisors(b)[1:]
    indices = [n//d for d in ds]
    columns = rows(ref, length)
    offset, sigma, _ = columns[index]
    t = scan_start(n, offset, ref)
    assert min(indices) > isqrt(X)
    assert all(gcd(d, pi) == 1 and n//d in terms(n, pi) for d in ds)
    # Rebuild A first from the original two signed Z differences.
    def z(ell, k):
        base = t + 3*H*ell
        return sum((sum(terms(base+G+j, pi).values()) -
                    sum(terms(base+j, pi).values())) << (TOP-j) for j in range(1, k+1))
    assert all(phi(n//r) == phi(n//b)*phi(b//r) for r in ds)
    intact = z(2*N+1, length)-z(2*N, length)-z(ref+1, M)+z(ref, M)
    # Collect the actual terms at every occurrence of each divisor index.
    # The columns can overlap beyond 2m, so keep every occurrence there.
    early, late = defaultdict(int), defaultdict(int)
    seen = Counter()
    for base, sign, k in columns:
        assert t+base+TOP < 4*X
        for j in range(1, TOP+1):
            x = t+base+j
            if j <= 2*M and (base, j) != (offset, J):
                assert x != n and gcd(n, x) <= isqrt(X)
            for d, value in terms(x, pi).items():
                if j <= 2*M and d in indices:
                    seen[d] += 1
                    assert (base, j) == (offset, J) and j <= k
                bucket = early if j <= k else late
                bucket[d] += sign * (value << (TOP-j))
    assert seen == Counter(indices) and sum(early.values()) == intact
    assert all(early[z] == sigma*(phi(z) << (TOP-J)) for z in indices)
    fixed = sum(value for z, value in early.items() if z not in indices)
    omitted = sum(late.values())
    fixed_late = sum(value for z, value in late.items() if z not in indices)
    tail_bound = 8*(4*X+TOP+2)
    for mask in range(1, 1 << len(ds)):
        kept = [z for i, z in enumerate(indices) if not (mask >> i) & 1]
        # Rebuild masked lists using the global index mask. Compare against
        # the prediction using only the single marked input.
        remaining = fixed + sum(early[z] for z in kept)
        deleted = [sigma*(phi(n//d) << (TOP-J))
                   for i, d in enumerate(ds) if (mask >> i) & 1]
        assert intact-remaining == sum(deleted)
        change = omitted - (fixed_late+sum(late[z] for z in kept))
        # Geometric majorant includes every slot beyond TOP as well.
        assert abs(change) + tail_bound <= 8*(4*X+2*M+2) << (TOP-2*M)
        estimate = (intact*GRID//UNIT - sum(v*GRID//UNIT for v in deleted))
        assert abs(estimate*UNIT - remaining*GRID) <= (1+len(ds))*UNIT
        counts["masks"] += 1
        counts["nonzero late changes"] += change != 0
    counts["marked trials"] += 1


def controls():
    # Properness, the small-prime sieve and full exponents are distinct tests.
    n = 2*11**2*13
    assert 1 not in terms(n, 210) and n not in terms(n, 210)
    assert n//2 not in terms(n, 210) and n//11 in terms(n, 210)
    assert phi(n//11)*phi(11) != phi(n)
    assert phi(n//121)*phi(121) == phi(n)
    # A genuine cancellation at height two, outside the height-one box.
    ps = [phi(2431//d) for d in divisors(2431)]
    assert sum(v*w for v, w in zip(ps, (0, -2, 1, 2, -2, 2, -1, 2))) == 0
    # With small n/d, another list can contain the same literal index.
    n, d = 10900604, 11*13*17*19
    t = scan_start(n, 3*H*2*N, 0)
    other = t + G + 7
    assert n//d == 236 and gcd(n, other) > 1
    assert 236 in terms(n, 210) and 236 in terms(other, 210)
    assert n//d < isqrt(X) and other != n


def ideal_masks():
    # Exhaust the mask space on three independent base-four digits.
    digits = tuple(product(range(4), repeat=3))
    words = {m: [sum(v for i, v in enumerate(x) if (m >> i) & 1) % 4
                 for x in digits] for m in range(8)}
    for ell in (1, 2, 3):
        for r, s in product(words, repeat=2):
            hist = Counter((ell*(u-v)) % 4 for u, v in zip(words[r], words[s]))
            assert hist[0]-hist[2] == len(digits)*(r == s) and hist[1] == hist[3]
            counts["Gram entries"] += 1
    for size in (1, 2, 3):
        for family in combinations(range(1, 8), size):
            independent = size < 3 or family[0]^family[1]^family[2] != 0
            hist = Counter(zip(*(words[m] for m in family)))
            assert (len(hist) == 4**size and set(hist.values()) == {4**(3-size)}) == independent
            counts["independent families"] += independent


def check():
    counts.clear()
    geometry()
    for pi in (2, 210):
        for site in SITES:
            coefficient(site, pi, 1, 1 if site != SITES[-1] else 3)
            if site != SITES[-1]:
                n, _, high, exposed = site
                # Groups with b=13*17 and u=1 or 11.
                for u in (1, 11):
                    coefficient((n, 11, high, exposed), pi, u, 3)
            for length, ref, index in product((16, M), (0, 1), range(8)):
                masked(site, pi, length, ref, index)
        # This site tests only the coefficient bound at height 2^(4s), s=1.
        coefficient((10888499, 11, 389, (1217,)), pi, 1, 16)
    controls()
    ideal_masks()
    assert counts["nonzero late changes"] > 0
    assert counts["independent families"] == 56
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
