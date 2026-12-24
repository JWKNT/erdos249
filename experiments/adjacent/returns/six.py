"""Certify six visible strict returns using exact integer arithmetic."""

CASES = [
    # Scale, depth, positive centers, negative centers
    (128, 128, (311, 320, 324), (336, 338, 339)),
    (256, 259, (650, 659, 688), (639, 654, 667)),
    (512, 513, (1260, 1287, 1331), (1323, 1325, 1374)),
    (1024, 1024, (2604, 2606, 2723), (2523, 2666, 2695)),
    (2048, 2049, (5052, 5112, 5313), (4922, 5078, 5432)),
    (4096, 4100, (10194, 10564, 10820), (10062, 10886, 10974)),
]
TERMS = 80


def half_totients(limit):
    phi = list(range(limit + 1))
    for p in range(2, limit + 1):
        if phi[p] == p:
            for n in range(p, limit + 1, p):
                phi[n] -= phi[n] // p
    return [v // 2 for v in phi]


def check(scale, depth, pos, neg):
    indices = pos + neg
    assert len(set(indices)) == 6
    assert all(24 * scale <= 10 * i <= 27 * scale for i in indices)
    assert scale <= depth and 100 * depth <= 103 * scale
    assert all(depth + 5 <= i - 1 - depth <= 2 * depth + 2 for i in indices)
    a = half_totients(max(indices) + TERMS + 2)

    def value(offset):
        return sum(a[i + offset] for i in pos) - sum(a[i + offset] for i in neg)

    current = value(-depth - 1)
    first = value(0)
    assert current % 2 == first % 2 == 1
    assert value(1) == -2 * first

    # Calculate the finite columns directly, starting with the current positions.
    column = 0
    for offset in range(-depth, 0):
        column = 2 * column + value(offset)
    columns = column, 2 * column + first, 4 * column
    levels = tuple((v & -v).bit_length() for v in columns)
    m = levels[0]
    assert levels == (m, 1, m + 2)
    assert scale.bit_length() < m <= depth and 5 * m <= 4 * scale

    # At center i the tail starts with a[i]/2. The omitted terms,
    # scaled by 2**TERMS, have magnitude at most (i+TERMS+1)/2.
    total = 0
    for offset in range(TERMS):
        total = 2 * total + value(offset)
    radius = 3 * (max(indices) + TERMS + 1)
    assert abs(total) > radius
    assert (abs(total) + radius) * scale < 2**TERMS
    # Round away from zero so the printed decimal is a certified upper bound.
    bound = ((abs(total) + radius) * 10**10 + 2**TERMS - 1) >> TERMS
    print(f"X={scale} K={depth} current={current} A={first} "
          f"levels={levels} |T|<=0.{bound:010d}")


if __name__ == "__main__":
    for case in CASES:
        check(*case)
