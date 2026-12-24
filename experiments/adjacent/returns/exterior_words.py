"""Finite matched multipliers for chen-exterior-words.md, with exact errors.

Run python3 -B experiments/adjacent/returns/exterior_words.py from the root.
The small examples use the prefix congruences directly, with shorter rises
and slot-dependent digit widths. They do not instantiate the asymptotic sieve.
"""
from itertools import combinations
from vertical import a, level, prefix


def check_pairing(N, U, F):
    K = 9*N-1-U
    assert K >= 64 and K+F+3 <= U-N < U <= 2*K+2
    assert U % 4 == 3 and 2*a(U) == U-1 and a(U-N) % 2 == 0
    assert (U-N)+K+1 == 8*N


def check(y, h, t, W, U, last_widths, expected, common_depth=None):
    n, X = 81, 1 << y
    J, F = (64*n*X-1).bit_length(), (3072*n*X-1).bit_length()
    G = (128*F-1).bit_length()
    assert len(last_widths) == h and t < F-h < F < n
    assert 2*a(6*n) == 162 and level(162) == 2
    assert {w % (1 << h) for w in W} == set(range(3, 1 << h, 4))
    print("scale", X, "h, t, J, F, G", (h, t, J, F, G))
    records, totals, errors = set(), {}, {}
    for w in W:
        assert X < w <= 2*X and 2*a(w) == w-1 and w % 4 == 3
        N = 6*n*w
        x, z = 9*N, 8*N
        check_pairing(N, U, F)
        if common_depth is not None:
            check_pairing(N, x-1-common_depth, F)
        A = a(x)-a(z)
        assert A == a(N) == 81*(w-1)
        C = prefix(x, z)
        assert C % (1 << h) == 0
        levels = [level(C)]
        for i in range(t+1):
            inc = a(x+i)-a(z+i)
            if i:
                assert inc % (1 << (h+i)) == 0
            C = 2*C+inc
            levels.append(level(C))
        assert (C-(A << t)) % (1 << (h+t)) == 0
        assert levels == [expected[w]] + list(range(2, t+3))
        assert levels[0] > levels[1] and levels[0] <= 64
        print("prime", w, "levels", levels)

        # Units 2^(-F) for all observations.  The bound on the omitted
        # infinite tail uses T_{m} <= (m+1)/2 for each nonnegative tail.
        total, error, record = 0, (x+F+3)//2, []
        for r in range(t+1, F+1):
            width = last_widths[r-F+h-1] if r > F-h else 2-r%2
            high = J-width
            low = max(1, r-G)
            if r > F-h:
                mask = 0
                error += 1 << (high+F-r)
            else:
                mask = ((1 << min(r+h, high))-1) >> low << low
                if low > 1:
                    error += 1 << (low+F-r)
            for v, sign in [(a(x+r), 1), (a(z+r), -1)]:
                assert 0 <= v < 1 << J
                record.append((v % 2, v >> high))
                total += sign*((v & mask) << (F-r))
        records.add(tuple(record))
        totals[w], errors[w] = total, error
    assert len(records) == 1
    for w, v in combinations(W, 2):
        k = level(w-v)-1
        assert 2 <= k <= h-1
        unit = 1 << F
        period = unit << (k+1)
        measured = (totals[w]-totals[v]) % period
        deviation = abs(measured-period//2)
        assert 8*(errors[w]+errors[v]) < unit < 8*deviation
        assert (measured << G) % unit == 0
        print(w, v, "period", period//unit, "scaled residue",
              (measured << G)//unit, "denominator", 1 << G,
              "error ceiling in millionths",
              (10**6*(errors[w]+errors[v])+unit-1)//unit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check(24, 3, 4, [21172439, 20482619], 51449026891, [2, 3, 5],
          {21172439: 4, 20482619: 4}, common_depth=30869416482)
    check(23, 4, 2, [12190231, 12053611, 11973167, 11109331],
          29622261479, [4, 3, 3, 3],
          {12190231: 5, 12053611: 14, 11973167: 5, 11109331: 6})
