"""Exact comparison at N = 2**j p, j >= 2, p an odd prime, 2**11 <= N < 2**23."""
from array import array

from check_close_one import phi, tail96

BITS = 96
CAP = 48
STOP = 1 << 23


def totients():
    values = array('I', range(STOP + BITS))
    for p in range(2, len(values)):
        if values[p] == p:
            for v in range(p, len(values), p):
                values[v] -= values[v] // p
    return values


def precision(label):
    m = (label & -label).bit_length()
    assert 1 <= m <= CAP
    return m


def bounds(delta, rem):
    assert delta * (delta + rem) > 0
    return sorted((abs(delta), abs(delta + rem)))


def scan():
    f = totients()
    q = 3
    rows = {}
    for n in range(1 << 11, STOP, 4):
        j = (n & -n).bit_length() - 1
        p = n >> j
        if p == 1 or f[p] != p - 1:
            continue
        # The same odd middle column works for both pairs.
        if q - 1 < n - q + 3:
            q = (3 * n // 5) | 3
            while f[q] != q - 1 or f[q - 1] % 4:
                q += 4
        k = n - q
        assert k + 3 <= q - 1 and q + 1 <= 2 * k + 2 and k >= CAP
        assert q % 4 == 3 and not (f[q - 1] % 4 or f[q + 1] % 4)
        assert f[n] == (p - 1) << (j - 1)
        a, b = f[n] // 2, f[n + 1] // 2
        prefix = sum((f[n - 1 - i] // 2) << i for i in range(CAP))
        m = (precision(prefix + a), precision(2 * prefix + a + b))
        base = (min(precision(prefix), precision(a)),
                min(precision(2 * prefix + a), precision(b)))
        assert all(x >= y for x, y in zip(m, base))
        z = sum((f[n + i] // 2) << (BITS - 1 - i) for i in range(BITS))
        rem = (n + BITS + 2) // 2
        raw = (bounds(z - (a << BITS), rem), bounds(2 * z - ((a + b) << BITS), 2 * rem))
        norm = [[v << (CAP - bit) for v in pair] for pair, bit in zip(raw, m)]
        if a == b:
            assert m[1] == m[0] + 1 and norm[0] == norm[1]
        else:
            assert norm[0][1] < norm[1][0] or norm[1][1] < norm[0][0], (n, m, raw)
        assert raw[0][1] < raw[1][0] or raw[1][1] < raw[0][0]
        win = int(norm[1] < norm[0])
        key = (min(j, 10), 'left' if m[0] > m[1] else 'right' if m[0] < m[1] else 'tie')
        row = rows.setdefault(key, [0] * 7 + [None])
        row[0] += 1
        row[1] += m[win] > m[1 - win]
        row[2] += raw[win] > raw[1 - win]
        assert norm[win][1] < 1 << (BITS + CAP) or norm[win][0] > 1 << (BITS + CAP)
        row[3] += norm[win][1] < 1 << (BITS + CAP)
        row[4] += a == b
        row[5] += m[win] > base[win]
        assert all(x[1] < 1 << (BITS + y) or x[0] > 1 << (BITS + y)
                   for x, y in zip(raw, base))
        row[6] += (norm[win][1] < 1 << (BITS + CAP)
                   and all(x[0] > 1 << (BITS + y) for x, y in zip(raw, base)))
        best = row[-1]
        if best is None or norm[win][1] < best[0]:
            row[-1] = (*norm[win], n, j, p, k, *m, win)
        else:
            assert norm[win][0] > best[1]
    return rows


def main():
    rows = scan()
    print('j_group', 'higher', 'centers', 'higher_wins', 'reversed', 'under_one', 'tied_score',
          'winner_gained', 'needs_gain',
          'lo144', 'hi144', 'N', 'j', 'p', 'K', 'm0', 'm1', 'winner', sep='\t')
    for key, row in sorted(rows.items()):
        lo, hi, n, j, p, k, m0, m1, win = row[-1]
        # Independent trial division for every group winner.
        q = n - k
        assert phi(p) == p - 1 and n == p << j
        assert phi(q) == q - 1 and phi(q - 1) % 4 == phi(q + 1) % 4 == 0
        for i, bit in ((n, m0), (n + 1, m1)):
            diff = sum(((phi(i - t) - phi(i - 1 - t)) // 2) << t for t in range(bit))
            assert precision(diff) == bit
        z = tail96(n - 1)
        x = (z << win) - (sum(phi(n + i) // 2 for i in range(win + 1)) << BITS)
        shifted = bounds(x, ((n + BITS + 2) // 2) << win)
        assert [v << (CAP - (m0, m1)[win]) for v in shifted] == [lo, hi]
        print(*key, *row[:-1], *row[-1], sep='\t')


if __name__ == '__main__':
    main()
