"""Outward integer bounds for §7 of paired-intact-pair-entropy.md."""

from array import array

M = 10_000
SCALE = 10**14
LIMIT = 60
ETA = 1442
INTERVALS = ((ETA, 1650), (1650, 3999))


def ceil_ratio(numerator, denominator):
    return -(-numerator // denominator)


def envelopes():
    """Lower and upper bounds on A_0 and B_0, scaled by SCALE."""
    a, upper_a, b, upper_b = [
        array("q", [SCALE]) * (M + 1) for _ in range(4)
    ]
    for i in range(M, LIMIT * M):
        j = i - M
        a.append(max(0, a[i] - ceil_ratio(upper_a[j], i)))
        upper_a.append(upper_a[i] - a[j + 1] // (i + 1))
        b.append(max(0, b[i] - ceil_ratio(upper_b[j] - a[j + 1], i)))
        upper_b.append(upper_b[i] - max(0, b[j + 1] - upper_a[j]) // (i + 1))
        assert 0 <= a[-1] <= upper_a[-1] <= SCALE
        assert 0 <= b[-1] <= upper_b[-1] <= SCALE
    return a, upper_a, b, upper_b


def upper_log_ratio(right, left):
    """Upper bound for SCALE times ln(right / left) via the atanh series."""
    numerator = right - left
    denominator = right + left
    assert 0 < numerator < denominator
    total = sum(
        ceil_ratio(2 * SCALE * numerator**i, i * denominator**i)
        for i in range(1, 23, 2)
    )
    tail = ceil_ratio(
        2 * SCALE * numerator**23,
        23 * denominator**21 * (denominator**2 - numerator**2),
    )
    return total + tail


def triple_correction(left, right):
    """Lower bound from (14) and (15), using only whole cells."""
    # prefix[j] - prefix[i] bounds SCALE times the integral of 1 + 1/u
    # over [i/M,j/M] from below for 1 <= i <= j.
    prefix = [0]
    for i in range(1, M + 1):
        prefix.append(prefix[-1] + SCALE // i + SCALE // M)
    total = 0
    for c in range(left, right - 9, 10):
        d = c + 10
        lo = ceil_ratio(left + d, 2)
        hi = (right + c) // 2
        subtotal = 0
        for x in range(lo + 10, hi + 1, 10):
            for y in range(lo + 10, hi + 1, 10):
                u = min(hi, 7999 - x - y)
                if u > lo:
                    subtotal += (prefix[u] - prefix[lo]) * 100 * (x + y) // (4 * M * x * y)
        total += 10 * subtotal // M
    return total


def large_second_prime():
    """The triangle 0.4 <= v <= u and v + u <= 1, on mesh 1/5000."""
    mesh = 5_000
    gain = mass = 0
    for i in range(2000, 2500):
        for j in range(i, mesh - i + 1):
            # Upper bound on every intersecting cell using lower endpoints.
            mass += ceil_ratio(SCALE, i * j)
            # Lower bound on full cells only. The minimum of the affine
            # expressions occurs at v = i / mesh and u = (j + 1) / mesh.
            if j > i and i + j + 2 <= mesh:
                lower = min(2 * (i - 2000), i + mesh - j - 1 - 4279)
                gain += max(lower, 0) * SCALE // (2 * mesh * (i + 1) * (j + 1))
    return gain, mass


def certify():
    a, upper_a, b, upper_b = envelopes()
    weighted_means = sum(
        (a[i + 1] + b[i + 1]) * M // ((i + M) * (i + M + 1))
        for i in range(LIMIT * M)
    )
    weighted_means += sum(a[1 : (LIMIT - 1) * M + 1]) // (
        2 * (LIMIT + 1) ** 2 * M
    )
    residual = SCALE - sum(
        ceil_ratio(upper_b[i] * M, (i + M) * (i + M + 1))
        for i in range(LIMIT * M)
    ) - ceil_ratio(upper_b[-1], LIMIT + 1)
    # A_1(u) <= B_0(u) <= B_0(5) for u >= 5.
    peak = upper_b[5 * M]
    high, mass = large_second_prime()
    # Check that the h term covers both losses.
    loss = ceil_ratio(peak * upper_log_ratio(4, 3), SCALE) + ceil_ratio(3 * mass, 5)
    assert loss < residual

    def density_numerator(i):
        # Lower bound for SCALE times A_1(1/x - 1)
        # throughout i/M <= x <= (i+1)/M.
        u_max = ceil_ratio(M * M, i) - M
        u_min = M * M // (i + 1) - M
        return max(0, b[u_max] - upper_a[u_min])

    small = 0
    for i in range(ceil_ratio(M, LIMIT + 1), ETA):
        lower = density_numerator(i)
        small += min(lower // 3, lower * (ETA - i - 1) // (i + 1))
    small //= M

    tent = penalty = triples = 0
    for left, right in INTERVALS:
        for i in range(left, right):
            tent += density_numerator(i) * min(i - left, right - i - 1) // (
                M * (i + 1)
            )
            log_upper = upper_log_ratio(right + i, left + i)
            penalty += ceil_ratio(log_upper**2, 2 * SCALE * M)
        triples += triple_correction(left, right)

    three = weighted_means - 6 * SCALE // 5 + tent - penalty + triples + high
    four = three + small
    print("Scale", SCALE)
    print("Weighted means, residual, upper bound at five", weighted_means, residual, peak)
    print("Small sizes, tents, penalty, triples", small, tent, penalty, triples)
    print("High sizes, mass upper, combined loss upper", high, mass, loss)
    print("Without the modular count", three)
    print("With the modular count", four)
    assert three > 2765 * SCALE // 10_000
    assert four > 2820 * SCALE // 10_000


if __name__ == "__main__":
    certify()
