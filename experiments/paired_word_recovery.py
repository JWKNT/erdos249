"""Exact reduced row recovery. Run python3 -B experiments/paired_word_recovery.py.

This enumerates all rows of a finite test, so the optimal success count is
the number of distinct records. It does not rely on prime-report heuristics
or on asymptotic choices of constants.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt

X = 1 << 22
M = X.bit_length()
G = 10826222 - 10822538
N, H, PI = 128, 140, 210
H0, D = 3 * H, 6 * H
START_N = 4 * ((852 * X + 3999) // 4000)
BASE = 3 * START_N - 3
ROWS = range(N, 2 * N)
LENGTHS = (23, 16)
Q, MAX_BITS = 4, 8
UNIT = 1 << M
# ceil(m**(5/8)) and floor(m**(3/4)), computed just with integers.
LOW = next(x for x in range(M + 1) if x**8 >= M**5)
HIGH = max(x for x in range(M + 1) if x**4 <= M**3)
OFFSETS = tuple((u * H0 + v * G, (-1) ** (u + v))
                for u in (0, 1) for v in (0, 1))


@lru_cache(None)
def phi(n):
    result, rest, p = n, n, 2
    while p * p <= rest:
        if rest % p == 0:
            result -= result // p
            while rest % p == 0:
                rest //= p
        p = 3 if p == 2 else p + 2
    if rest > 1:
        result -= result // rest
    return result


@lru_cache(None)
def value(n):
    """Evaluate V from its defining proper divisors, then check the sieve."""
    total = 0
    for a in range(2, isqrt(n) + 1):
        if n % a:
            continue
        b = n // a
        if gcd(a, PI) == 1:
            total += phi(b)
        if a != b and gcd(b, PI) == 1:
            total += phi(a)
    smooth = n
    for p in (2, 3, 5, 7):
        if n % p == 0:
            smooth -= smooth // p
    assert total == smooth - int(gcd(n, PI) == 1) - phi(n)
    assert 0 <= total <= n
    return total


def word(numerator, power, bits=MAX_BITS):
    """Initial bits of the fractional part, including negative numerators."""
    return ((numerator << bits) >> power) % (1 << bits)


@lru_cache(None)
def prefix(t, index, length):
    """Integer numerator of the two-sided prefix Z with denominator 2**M."""
    base = t + H0 * index
    return sum((value(base + G + s) - value(base + s)) << (M - s)
               for s in range(1, length + 1))


def difference(t, index, length):
    return prefix(t, index + 1, length) - prefix(t, index, length)


def signed_grid(t, r, cutoff, reference):
    """A_(K-j-ell)(t+ell,r) at all Q(Q+1) positions, in units 2**(-M)."""
    result = []
    for ell in range(Q):
        ref = difference(t + ell, reference, M)
        block = []
        for j in range(2 * Q, 3 * Q + 1):
            length = cutoff - j - ell
            assert 1 <= length <= cutoff
            current = difference(t + ell, 2 * r, length)
            unshifted = difference(t, 2 * r, length + ell)
            assert (current - (unshifted << ell)) % UNIT == 0
            block.append(current - ref)
        for col in range(Q):
            s = cutoff - 2 * Q - col
            slot = sum(sign * value(t + D * r + shift + s)
                       for shift, sign in OFFSETS)
            assert block[col] - block[col + 1] == slot << (M - s + ell)
        result.extend(x % UNIT for x in block)
    return tuple(result)


def omitted(t, r, cutoff, starts, lists):
    """All omitted words at the original cutoff, with a certified zero tail."""
    record = []
    for shift, _ in OFFSETS[:lists]:
        base = t + D * r + shift
        for ell in range(starts):
            for s in range(cutoff + 1, M + MAX_BITS + 1):
                n = base + ell + s
                w = word(value(n), s)
                # The varying starts reveal overlapping bit windows.
                e = s + ell
                shared = word(value(base + e), e, MAX_BITS + ell)
                assert w == shared % (1 << MAX_BITS)
                record.append(w)
            s = M + MAX_BITS + 1
            # (base+ell+s)/2**s decreases from here, and V(x) <= x.
            assert ((base + ell + s) << MAX_BITS) < 1 << s
    return tuple(record)


def metrics(rows):
    """Recoverable rows with optimal tie-breaking, singleton rows, largest bin."""
    counts = Counter(rows)
    assert sum(counts.values()) == N
    return len(counts), sum(n == 1 for n in counts.values()), max(counts.values())


def distance(rows, bits=5):
    """Minima of Hamming distance and count of disjoint coordinate balls."""
    step = UNIT >> bits
    shortest_word = shortest_real = len(rows[0])
    for left, right in combinations(rows, 2):
        hamming = sum(a // step != b // step for a, b in zip(left, right))
        separate = 0
        for a, b in zip(left, right):
            delta = abs(a - b)
            separate += 2 * step < delta < UNIT - 2 * step
        shortest_word = min(shortest_word, hamming)
        shortest_real = min(shortest_real, separate)
    return shortest_word, shortest_real


def experiment(t, cutoff):
    base_list, grid0, grid1 = [], [], []
    for r in ROWS:
        start = t + D * r
        base_list.append(tuple((value(start + s) << (M - s)) % UNIT
                               for s in range(cutoff, cutoff - HIGH - 1, -1)))
        grid0.append(signed_grid(t, r, cutoff, 0))
        grid1.append(signed_grid(t, r, cutoff, 1))
    sparse = [row[LOW:] for row in base_list]
    distances = [distance(rows) for rows in (sparse, base_list, grid0, grid1)]
    # Changing the known reference preserves the circular pairwise distances.
    assert distances[2][1] == distances[3][1]
    records = []
    for rows in (sparse, base_list, grid0, grid1):
        records.append([tuple(word(x, M) for x in row) for row in rows])
    for starts, lists in ((1, 1), (1, 4), (Q, 4)):
        records.append([omitted(t, r, cutoff, starts, lists) for r in ROWS])

    results = []
    for bits in range(1, MAX_BITS + 1):
        shift = MAX_BITS - bits
        result = [metrics(bytes(w >> shift for w in row) for row in rows)
                  for rows in records]
        if results:
            for prev, now in zip(results[-1], result):
                assert prev[0] <= now[0] and prev[1] <= now[1] and prev[2] >= now[2]
        # Compare nested subsets of exactly the same coordinates.
        assert result[0][0] <= result[1][0]
        assert result[4][0] <= result[5][0] <= result[6][0]
        results.append(result)
    return results, distances, metrics(sparse)


def five_bit_lists(t, cutoff):
    """Check each of the four remote lists separately, on the same 128 rows."""
    for shift, _ in OFFSETS:
        actual = [tuple(word(value(t + D * r + shift + s), s, 5)
                        for s in range(cutoff - HIGH, cutoff + 1))
                  for r in ROWS]
        tails = [tuple(w >> (MAX_BITS - 5)
                       for w in omitted(t + shift, r, cutoff, 1, 1))
                 for r in ROWS]
        yield metrics(actual)[0], metrics(tails)[0]


def limits(items):
    lo, hi = min(items), max(items)
    return str(lo) if lo == hi else f"{lo}-{hi}"


def check():
    assert (M, G, START_N, LOW, HIGH) == (23, 3684, 3573548, 8, 10)
    assert D == 2 * H0 and H0 % PI == 0
    indices = [0, 1, 2] + list(range(2 * N, 4 * N))
    bases = sorted(BASE + i * H0 + v * G for i in indices for v in (0, 1))
    span = 11 + Q - 1 + M + MAX_BITS
    assert all(b - a >= span for a, b in zip(bases, bases[1:]))
    assert bases[-1] + span < 3 * X
    assert 852 * X <= 1000 * START_N and 1000 * (START_N + 4) <= 878 * X
    print("X m n G H N Q first-j last-j", X, M, START_N, G, H, N, Q, LOW, HIGH)
    print("Entries are optimal counts out of", N, "rows. Ranges cover all 12 starts.")
    for cutoff in LENGTHS:
        trials = [experiment(BASE + j0, cutoff) for j0 in range(12)]
        print("K", cutoff)
        print("q  sparse  trailing  grid0  grid1  omitted1  omitted4  omitted4xQ")
        for q in range(1, MAX_BITS + 1):
            counts = [limits([trial[0][q - 1][i][0] for trial in trials])
                      for i in range(7)]
            print(q, *counts)
        print("q=5 first start (optimal, singleton, largest class)", trials[0][0][4])
        print("q=5 singleton rows",
              *(limits([trial[0][4][i][1] for trial in trials]) for i in range(7)))
        for i, name in enumerate(("sparse", "trailing", "grid0", "grid1")):
            print("q=5", name, "min distances (word, circular)",
                  *(limits([trial[1][i][v] for trial in trials]) for v in (0, 1)))
        print("sparse exact angles", limits([trial[2][0] for trial in trials]))
        all_lists = [item for j0 in range(12) for item in five_bit_lists(BASE + j0, cutoff)]
        print("q=5 over all single lists (trailing, omitted)",
              limits([a for a, _ in all_lists]), limits([b for _, b in all_lists]))

        # Regression checks on the full records, including negative controls.
        assert all(trial[0][2][1][0] == N for trial in trials)
        assert all(trial[0][1][i][0] == N for trial in trials for i in (2, 3))
        assert all(actual == N for actual, _ in all_lists)
        if cutoff == M:
            assert all(2 <= tail <= 4 for _, tail in all_lists)
            assert all(trial[0][1][6][0] == 1 for trial in trials)
            assert limits([trial[0][4][6][0] for trial in trials]) == "83-107"
            assert min(trial[1][2][1] for trial in trials) == 5
        else:
            assert all(127 <= tail <= 128 for _, tail in all_lists)
            assert all(trial[0][0][6][0] == N for trial in trials)
            assert min(trial[1][2][1] for trial in trials) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O for the exact checks.")
    check()
