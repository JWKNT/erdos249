"""Exact four-start proper-divisor tests on two strict gaps. Run with python3 -B."""
from math import isqrt

from paired_power import PAIRS, check_partner, a, phi

CASES = [
    (22, 5, (1801232, 1821968, 1800336, 1822864)),
    (23, 13, (3628908, 3637612, 3607660, 3658860)),
    (23, 17, (3576808, 3679720, 3569128, 3687400)),
    (23, 19, (3599888, 3633424, 3573264, 3660048)),
]
TOP = 64
UNIT = 1 << (TOP+3)


def mu(n):
    ans, p = 1, 2
    while p*p <= n:
        if n % p == 0:
            ans = -ans
            n //= p
            if n % p == 0:
                return 0
        p += 1
    return -ans if n > 1 else ans


def output(m, n, g, weight):
    J = m+10
    value = 0
    for h in range(-2, J+1):
        value = 2*value+weight*(phi(3*(n+g)+h)-phi(3*n+h))
        if h % 3 == 0:
            value += mu(n+h//3)-mu(n+g+h//3)
    return ((value + (1 << (J-1))) >> J) % 8


def signed(data):
    return data[0]+data[1]-data[2]-data[3]


def measure(m, n, G, ell):
    z = 3*n+ell
    assert phi(z) == z-1
    keep = 15 | (3 << (m//2)) | (63 << (m-5))
    full = affine = proper = band = deleted = 0
    record = []
    for i in range(-2, TOP+1):
        for off, sign in ((0, -1), (G, 1)):
            t = 3*n+off+i
            c = sign << (TOP-i)
            full += c*phi(t)
            band += c*(phi(t) & keep)
            if t == z:
                deleted += c*phi(t)
                continue
            d = t & -t
            r = t//d
            assert r > 1
            record.append(d)
            affine += c*phi(d)*(r-1)
            proper += c*sum(phi(d*f) for k in range(2, isqrt(r)+1)
                            if r % k == 0 for f in {k, r//k})
    assert full == deleted+affine-proper
    radius = 3*n+G+TOP+2
    assert 160*(abs(band % UNIT-UNIT//2)+radius) < 17*(1 << TOP)
    return tuple(record), full, affine, deleted, proper, radius


def verify(m, ell, ns):
    X = 1 << (m-1)
    _, i, j, K = next(row for row in PAIRS if row[0] == m)
    G, g = i-j, (i-j)//3
    assert G == 3*g and g % 4 == 0 and 0 < g <= X//40
    check_partner(X, K, i, [j], 2*a(i)+a(i+1))
    assert len(set(ns)) == 4 and signed(ns) == 0
    for n in ns:
        assert n % 4 == 0 and 85*X <= 100*n <= 100*(n+m+2) <= 88*X
        for h in range(m+3):
            depth = K+3*(n+h)+2-j
            assert depth+3 <= j-1-K < i-1-K <= 2*depth+2
    records, full, aff, deleted, proper, errors = zip(
        *(measure(m, n, G, ell) for n in ns))
    assert len(set(records)) == 1 and signed(aff) == signed(deleted) == 0
    assert signed(full) == -signed(proper)
    r = signed(proper) % UNIT
    distance = min(r, UNIT-r)
    horizon = next(h for h in range(m+1) if
                   (distance-sum(errors))*1024*8**h > 56*UNIT)
    hits = [(idx+1, h, w, v) for idx, n in enumerate(ns)
            for h in range(horizon+3) for w in (-8, -2, 1, 2, 3)
            if (v := output(m, n+h, g, w)) in (3, 4, 5)]
    assert hits
    print(m, g, ell, distance, f"{distance/UNIT:.7f}", horizon+3, hits[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    for case in CASES:
        verify(*case)
