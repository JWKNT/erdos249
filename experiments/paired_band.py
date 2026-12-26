"""Integer checks for paired-band.md. Run with python3 -B."""
from math import isqrt

from mobius_digit import a, check_partner, mobius


def interval_phi(lo, hi):
    rem = list(range(lo, hi+1))
    vals = rem.copy()
    for p in mobius(isqrt(hi))[1]:
        for m in range(-lo % p, len(vals), p):
            vals[m] -= vals[m]//p
            while rem[m] % p == 0:
                rem[m] //= p
    return [v-v//q if q > 1 else v for q, v in zip(rem, vals)]


def scan(m, i, j, K):
    X = 1 << (m-1)
    g = (i-j)//3
    assert 3*g == i-j and 0 < g <= X//40 and g % 4 == 0
    (levels,) = check_partner(X, K, i, [j], 2*a(i)+a(i+1))
    # Illustrative bands at finite sizes, without the asymptotic CRT constraints.
    keep = 15 | (3 << (m//2)) | (63 << (m-5))
    start = 4*((85*X+399)//400)
    stop = 88*X//100-8
    lo, hi = 3*start-2, 3*(stop+g)+64
    assert 1 << m <= lo < hi < 2 << m
    phi = interval_phi(lo, hi)
    assert all(phi[z-lo] == 2*a(z) for z in (lo, hi, (lo+hi)//2))
    unit = 1 << 64
    radius = hi+2  # numerator bound for the omitted signed tail
    total = centers = preserved = hits = 0
    for n in range(start, stop+1, 4):
        depth = K+3*n+2-j
        assert depth+3 <= j-1-K < i-1-K <= 2*depth+2
        total += 1
        full = band = read = 0
        for ell in range(-2, 65):
            off = 3*n+ell-lo
            x, y = phi[off+3*g], phi[off]
            full = 2*full + (x-y)
            band = 2*band + ((x & keep)-(y & keep))
            if ell == m+10:
                read = full
        # The two numerators represent 8*t, so 8*(.85/64) = 17/160.
        distance = abs((band % (8*unit))-4*unit)
        assert abs(160*distance-17*unit) > 160*radius
        if 160*distance < 17*unit:
            centers += 1
            d = (full-band) % (8*unit)
            dist = min(d, 8*unit-d)
            assert abs(dist-unit) > radius
            close = dist < unit
            preserved += close
            # The finite reading for u=1 includes the actual Möbius correction.
            J = m+10
            for h in range(J//3+1):
                read += (mu[n+h]-mu[n+g+h]) << (J-3*h)
            digit = ((read+(1 << (J-1))) >> J) % 8
            hits += digit in (3, 4, 5)
            assert not close or digit in (3, 4, 5)
    assert hits >= preserved and centers
    print(m, g, levels, total, centers, preserved, hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check the assertions.")
    mu, _ = mobius(1 << 22)
    scan(17, 168767, 168407, 65583)
    scan(18, 323176, 315916, 131089)
    scan(19, 675372, 656748, 262164)
    scan(20, 1309013, 1296593, 524289)
    scan(21, 2629796, 2617736, 1048581)
    scan(22, 5241251, 5225243, 2097156)
    scan(23, 10826222, 10822538, 4194314)
