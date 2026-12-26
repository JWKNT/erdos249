"""Check the proper-divisor split on finite strict pairs. Run with python3 -B.

The finite masks come from paired_band.py. The offsets and thresholds are
illustrative. The resulting phases are exact dyadics, with floating point
used only for choosing integer cutoffs and displaying empirical means.
"""
from cmath import exp
from functools import lru_cache
from math import floor, isqrt, log, tau

from paired_band import a, check_partner, interval_phi

PAIRS = [
    (17, 168767, 168407, 65583),
    (18, 323176, 315916, 131089),
    (19, 675372, 656748, 262164),
    (20, 1309013, 1296593, 524289),
    (21, 2629796, 2617736, 1048581),
    (22, 5241251, 5225243, 2097156),
    (23, 10826222, 10822538, 4194314),
]


def phi(z):
    return 1 if z <= 2 else 2*a(z)


@lru_cache(None)
def parts(z):
    r = z
    for p in (2, 3, 5, 7):
        while r % p == 0:
            r //= p
    d = z//r
    divs = tuple((d*f, phi(d*f))
                 for k in range(2, isqrt(r)+1) if r % k == 0
                 for f in {k, r//k})
    # Keep a separate correction for smooth sites at these small scales.
    affine = phi(d)*(r-1)
    smooth = phi(z) if r == 1 else 0
    assert phi(z) == affine + smooth - sum(x for _, x in divs)
    return affine, smooth, divs


def split(m, n, G, vals, lo, cut):
    """Check (5) exactly, retaining both omitted edges instead of bounding them."""
    ell, top = m//2, 64
    z = 3*n+ell
    outside = deleted = linear = smooth = small = large = total = 0
    for i in range(-2, top+1):
        for offset, sign in ((0, -1), (G, 1)):
            t = 3*n+i+offset
            c = sign << (top-i)
            value = vals[t-lo]
            total += c*value
            if t == z:
                deleted += c*value
            elif 2 <= i <= m-4:
                aff, extra, divisors = parts(t)
                linear += c*aff
                smooth += c*extra
                for d, x in divisors:
                    if d <= cut[i]:
                        small += c*x
                    else:
                        large += c*x
            else:
                outside += c*value
    coefficient = -(1 << (top-ell))
    if ell-G >= -2:
        coefficient += 1 << (top-ell+G)
    assert deleted == coefficient*phi(z)
    assert total == outside + deleted + linear + smooth - small - large
    return tuple((v % (1 << (top+3)))/(1 << (top+3))
                 for v in (large+small, large, small))


def check(m, i, j, K):
    X, G = 1 << (m-1), i-j
    assert G % 12 == 0 and 0 < G <= 3*X//40
    check_partner(X, K, i, [j], 2*a(i)+a(i+1))
    keep = 15 | (3 << (m//2)) | (63 << (m-5))
    start = 4*((85*X+399)//400)
    stop = 88*X//100-8
    lo, hi = 3*start-2, 3*stop+G+64
    vals = interval_phi(lo, hi)
    cut = {u: floor(2**(u/(2-log(u, m)+1/8))) for u in range(2, m-3)}
    unit = 1 << 64
    sums = [0j]*3
    size = 0
    for n in range(start, stop+1, 4):
        depth = K+3*n+2-j
        assert depth+3 <= j-1-K < i-1-K <= 2*depth+2
        band = 0
        for u in range(-2, 65):
            v = 3*n+u-lo
            band = 2*band + ((vals[v+G] & keep)-(vals[v] & keep))
        diff = 160*abs(band % (8*unit)-4*unit)-17*unit
        assert abs(diff) > 160*(hi+2)
        if diff < 0:
            size += 1
            for k, phase in enumerate(split(m, n, G, vals, lo, cut)):
                sums[k] += exp(1j*tau*phase)
    print(m, G//3, size, *(f"{abs(s)/size:.5f}" for s in sums))
    parts.cache_clear()
    a.cache_clear()
    return size


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    print("m gap trials all large small")
    count = sum(check(*row) for row in PAIRS)
    assert count == 1726
    print(count, "signed decompositions verified")
