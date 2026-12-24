"""Both adjacent unit pairs around 2**j. The TSV contains exact integer bounds."""
from fractions import Fraction
from sys import stderr

from dyadic import inputs, v2


def pair(j, depth, a, side):
    n = 1 << j
    # s_(n-1) = (z + s_(n+159))/2**160.
    z = sum(a[j + i] << (159 - i) for i in range(160))
    rem = (n + 162) // 2
    left = j + side - 1
    label = sum((a[left + 1 - i] - a[left - i]) << i for i in range(j))
    assert label % n
    m = 1 + v2(label)
    assert m <= j and label % (1 << m) == 1 << (m - 1)
    # D_0 = s_(n-1) - a_n, D_1 = 2 s_(n-1) - a_n - a_(n+1).
    lo = (z << side) - (sum(a[j:j + side + 1]) << 160)
    hi = lo + (rem << side)
    assert lo * hi > 0
    sign = '+' if lo > 0 else '-'
    lo, hi = sorted((abs(lo), abs(hi)))
    # inputs() certifies that n-depth is a prime 3 mod 4 with
    # even predecessor entry. Its successor is divisible by 4.
    assert depth + 3 <= n - depth - 1 and n - depth + 1 <= 2 * depth + 2
    assert (n - depth) % 4 == 3 and (n - depth + 1) % 4 == 0
    return m, sign, lo, hi, 1 << (160 + m)


def main():
    print('j', 'K', 't', 'r', 'd', 'selected', 'm', 'sign', 'lo', 'hi', 'denom',
          sep='\t')
    records = []
    for j, K, _, *a in inputs():
        backward = sum(a[j - i] << (i - 1) for i in range(1, j + 1))
        t, r = v2(backward), v2(a[j + 1])
        assert t < j - 2
        chosen = int(t > r)
        for d in (0, 1):
            m, sign, lo, hi, denom = pair(j, K, a, d)
            if chosen == d:
                assert m == 1 + min(t, r)
            print(j, K, t, r, d, int(chosen == d), m, sign, lo, hi, denom, sep='\t')
            records.append((Fraction(lo, denom), Fraction(hi, denom), j, d, chosen))
    assert len(records) == 80
    records.sort()
    assert all(a[1] < b[0] for a, b in zip(records, records[1:]))
    selected = [row for row in records if row[3] == row[4]]
    assert len(selected) == 40
    for label, rows in [('both', records), ('selected', selected)]:
        best = rows[0]
        print(label, 'best j, d, upper bound', best[2], best[3], float(best[1]),
              'below one', sum(hi < 1 for lo, hi, *_ in rows), file=stderr)
    print('right selected', sum(row[3] for row in selected), file=stderr)
    print('selected smaller', sum(a[3] == a[4] for a in records
          if not any(b[2] == a[2] and b[1] < a[0] for b in records)), file=stderr)


if __name__ == '__main__':
    main()
