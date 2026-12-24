"""Integer certificates for the 6,560 signed subsets in chen-tiny.md."""
from itertools import product
from partners import a, check_pair, level

X = 1 << 20
BITS = 80
# Each row means (first pair) + (second pair) - (third pair) - (fourth pair).
ROWS = (
    (2762627, 2669387, 2727935, 2586741, 2778155, 2594417, 2750534, 2685332),
    (2810561, 2630021, 2527367, 2518883, 2823728, 2707984, 2632319, 2556467),
    (2770032, 2533682, 2622852, 2601372, 2731554, 2671190, 2634356, 2535940),
    (2642912, 2641296, 2580976, 2521156, 2811942, 2577248, 2693934, 2682666),
    (2750188, 2630788, 2747495, 2669705, 2794326, 2567326, 2625370, 2551196),
    (2774827, 2724041, 2737930, 2626632, 2788644, 2594846, 2576368, 2542192),
    (2817564, 2740166, 2801952, 2519792, 2716556, 2709153, 2690933, 2573483),
    (2822694, 2528354, 2580057, 2547927, 2798446, 2632456, 2774940, 2628044),
)
# Depth isolating each site, in row order, then within-row order.
DEPTHS = (
    1049883, 1050572, 1051011, 1049614, 1049171, 1049610, 1048766, 1049549,
    1049058, 1050369, 1048739, 1049795, 1049081, 1049665, 1048787, 1050363,
    1052617, 1048619, 1049989, 1048828, 1048939, 1048758, 1048997, 1049213,
    1052225, 1049401, 1049281, 1048756, 1049098, 1049241, 1048591, 1048654,
    1049380, 1049293, 1049267, 1048850, 1048951, 1048582, 1048595, 1050893,
    1048747, 1048578, 1048651, 1048633, 1048789, 1048998, 1048865, 1049785,
    1049221, 1048938, 1051465, 1049297, 1049117, 1048645, 1048670, 1048715,
    1049095, 1048590, 1048738, 1049575, 1048663, 1049116, 1048600, 1050149,
)
ALL_ROWS_ODD = 1056207


def parity(depth, sites):
    assert X <= depth and 100*depth <= 103*X
    assert all(depth+5 <= i-1-depth <= 2*depth+2 for i in sites)
    return [a(i-1-depth) & 1 for i in sites]


def certificate(row):
    for n, v in zip(row[::2], row[1::2]):
        check_pair(n, v)
    terms = list(zip(row, (1, -1, 1, -1, -1, 1, -1, 1)))

    def value(j):
        return sum(sign*a(i+j) for i, sign in terms)

    assert 2*value(0)+value(1) == 0
    p = sum(value(-h) << (h-1) for h in range(1, BITS+1))
    # The center and error radius of the entering tail in units 2^(-BITS-1).
    t = sum(value(h) << (BITS-h) for h in range(BITS))
    radius = sum(i+BITS+1 for i in row)
    return p, value(0), t, radius


def main():
    if not __debug__:
        raise SystemExit("Run without -O to verify all assertions.")
    sites = sum(ROWS, ())
    assert len(ROWS) == 8 and all(len(row) == 8 for row in ROWS)
    assert len(set(sites)) == len(sites) == len(DEPTHS)
    assert all(24*X <= 10*i <= 27*X for i in sites)
    for j, depth in enumerate(DEPTHS):
        mask = parity(depth, sites)
        assert sum(mask) == 1 and mask[j] == 1
    assert all(sum(parity(ALL_ROWS_ODD, row)) % 2 for row in ROWS)

    data = [certificate(row) for row in ROWS]
    count, lower, upper, norm = 0, 1 << (BITS+1), 0, 0
    for signs in product((-1, 0, 1), repeat=8):
        active = [j for j, x in enumerate(signs) if x]
        if not active:
            continue
        count += 1
        p, d, t = (sum(signs[j]*data[j][i] for j in active) for i in range(3))
        radius = sum(data[j][3] for j in active)
        m, r = 18-max(active), 2+min(active)
        assert r < m and m+2 <= BITS
        assert (level(p), level(2*p+d), level(4*p)) == (m, r, m+2)
        assert abs(t) > radius
        lower = min(lower, abs(t)-radius)
        upper = max(upper, abs(t)+radius)
        norm = max(norm, (abs(t)+radius) << (18-m))
    assert count == 3**8-1
    unit = 1 << (BITS+1)
    print(f"{count} rows checked, 0 < {lower}/{unit} <= |T| <= {upper}/{unit}")
    print(f"Minimum lower bound {lower/unit:.10g}, maximum upper bound {upper/unit:.10g}")
    print(f"Maximum normalized upper bound {norm/(unit << 18):.10g}")
    assert (lower << 29) > unit
    assert (upper << 13) < unit
    assert (norm << 24) < (unit << 18)


if __name__ == "__main__":
    main()
