"""Exact check of a common extra depth on three copies of one strict pair."""
from fractions import Fraction
from itertools import product
from math import isqrt
from partners import a, check_pair
from three_copies import main as check_originals

X = 1 << 23
F = 4 * 23
scale = 1 << (2 * F)
i, l = 12540623, 12061823
depths = (8388613, 8983614, 9978990)
shift = 75123
bins = 32


def matching_offsets():
    """Enumerate all common offsets through 100,000 without testing J parity."""
    limit = 100000
    precision = 64
    mask = (1 << precision) - 1

    def column(base):
        # Segment sieve, including 128 extra terms at the right end.
        high = base + limit + 128
        values = list(range(base, high + 1))
        rem = values.copy()
        for p in range(2, isqrt(high)+1):
            if any(p % d == 0 for d in range(2, isqrt(p)+1)):
                continue
            for j in range((-base) % p, len(values), p):
                values[j] -= values[j] // p
                while rem[j] % p == 0:
                    rem[j] //= p
        for j, q in enumerate(rem):
            if q > 1:
                values[j] -= values[j] // q
            values[j] //= 2
        # The scaled true tail is in [u, u+2) by recursion and truncation.
        u = 0
        labels = {}
        for j in reversed(range(len(values))):
            u = (u + (values[j] << precision)) // 2
            if 3 <= j <= limit:
                assert (u*bins & mask) + 2*bins < 1 << precision
                labels[j] = (values[j-1] % 2, (u*bins >> precision) % bins)
        return labels

    offsets = set(range(3, limit+1))
    for K in depths:
        upper = column(i+K+1)
        lower = column(l+K+1)
        offsets = {t for t in offsets if upper[t] == lower[t]}
    print("Common offsets through 100000 are", sorted(offsets))
    return sorted(offsets)


def check_shift(K, t):
    n, v = K + 1 + i, K + 1 + l
    k, w = n + t, v + t
    assert 24 * X <= 10 * v < 10 * n < 10 * k <= 27 * X
    assert K + t + 5 <= l < i <= 2 * K + 2
    assert k - w == i - l and (a(i) - a(l)) % 2
    assert (a(k-1) - a(w-1)) % 2 == 0
    assert check_pair(n, v)[0] > 5

    # With eta = 0, certify the entire bin for each true tail.
    def tail(x):
        u = sum(a(x+j) << (2*F-1-j) for j in range(2*F))
        # In scaled units, the omitted part is at most (x+2F+1)/2.
        bound = (x + 2*F + 2) // 2
        assert u*bins//scale == (u + bound)*bins//scale
        assert min(u % scale, scale - u % scale) > (1 << (F-1))
        return u, bound

    s, S = tail(k)
    r, R = tail(w)
    assert s*bins//scale % bins == r*bins//scale % bins
    J = s//scale - r//scale
    err = max(abs(s-r-R-J*scale), abs(s+S-r-J*scale))
    assert bins * err < scale
    # Twice T(t-1) = T(t) + a(k-1) - a(w-1).
    assert (J + a(k-1) - a(w-1)) % 2 == J % 2
    print(f"t={t} K={K} bin={s*bins//scale%bins} Jt={J} |error|<={(err*10**6+scale-1)//scale}/10^6")
    return k, w, J


def check_labels():
    # Exhaust a smaller dyadic grid, including equality at the threshold.
    width, extra = 6, 3
    for q, suffix in product(range(1 << extra), repeat=2):
        eta = Fraction(q, 1 << extra)
        images = set()
        for prefix in range(1 << width):
            x = Fraction((prefix << extra) + suffix, 1 << (width+extra))
            images.add(tuple(int(x*(1 << j)+eta) % 2 for j in range(1, width+1)))
        assert len(images) == 1 << width
    print("Checked the label bijection for all 64 boundary choices on six bits.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check_originals()
    offsets = matching_offsets()
    assert offsets == [2343, shift]
    first = [check_shift(K, offsets[0]) for K in depths]
    assert [J for _, _, J in first] == [-81886, 47208, 93156]
    rows = [check_shift(K, shift) for K in depths]
    assert [J for _, _, J in rows] == [116823, 541445, -163818]
    assert len({j for x, y, _ in rows for j in (x, y)}) == 6
    assert {j % 2 for _, _, j in rows} == {0, 1}
    check_labels()
