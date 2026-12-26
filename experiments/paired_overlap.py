"""Check the exact identities of paired-band and paired-deletion on overlapping windows."""
from math import gcd, isqrt

from paired_band import a, interval_phi


def phi(n):
    return 1 if n <= 2 else 2*a(n)


def check_proper(n):
    r = n
    for p in (2, 3, 5, 7, 11):
        while r % p == 0:
            r //= p
    d = n//r
    assert gcd(d, r) == 1
    if r == 1:
        return
    proper = sum(phi(z) for k in range(2, isqrt(r)+1) if r % k == 0
                 for z in {k, r//k})
    assert phi(n) == phi(d)*(r-1-proper)
    assert phi(r) == r-1-proper


def check_deletions():
    m, n0 = 17, 55708
    keep = 15 | (3 << (m//2)) | (63 << (m-5))
    trials = 0
    for g in (4, 8, 12, 120):
        G = 3*g
        lo, hi = 3*n0-2, 3*(n0+64)+G+64
        vals = interval_phi(lo, hi)
        for z in range(lo, hi+1):
            check_proper(z)
        for n in range(n0, n0+64, 4):
            terms = []
            for i in range(-2, 65):
                for off, sign in ((0, -1), (G, 1)):
                    z = 3*n+i+off
                    terms.append((z, sign << (64-i), vals[z-lo] & ~keep))
            total = sum(w*x for _, w, x in terms)
            for ell in range(1, 42):
                z = 3*n+ell
                coefficient = -(1 << (64-ell))
                if ell-G >= -2:
                    coefficient += 1 << (64-ell+G)
                residual = sum(w*x for t, w, x in terms if t != z)
                assert total-residual == coefficient*(vals[z-lo] & ~keep)
                trials += 1
    print(trials, "signed deletions verified, including overlaps")


def check_grids():
    for G in (1, 2, 3, 7, 12, 24, 360):
        for h in (3, 6, 13):
            grid = set()
            for mask in range(1 << h):
                delta = 0
                for i in range(1, h+1):
                    weight = 1 << (h-i)
                    if mask & weight:
                        delta += weight
                        if i > G:
                            delta -= weight << G
                assert (delta-(1-(1 << G))*mask) % (1 << h) == 0
                grid.add(delta % (1 << h))
            assert len(grid) == 1 << h
    print("21 complete grids verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the assertions.")
    check_deletions()
    check_grids()
