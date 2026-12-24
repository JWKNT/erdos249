"""Two real windows and a shortened exact residue comparison."""
from array import array
from collections import Counter
import sys

from check_cluster_depths import first_bit

TERMS = 64


def odd_depth(phi, n, d, x):
    for K in range(x, 103*x//100+1):
        u = n-1-K
        if u % 4 == 3 and phi[u] == u-1 and phi[u+d] % 4 == 0:
            assert K+4 <= u < u+d <= 2*K+2
            return K
    return 0


def check(j, phi):
    x = 1 << j
    y = 5*x//2
    end = y + (1 << (9*j//10))
    rows = [Counter() for _ in range(j)]
    examples = {}
    for d in (12, 24, 84, 120):
        for n in range(y, end-d+1):
            if phi[n] != phi[n+d]:
                continue
            m, h = first_bit(phi, n), first_bit(phi, n+d)
            if not 3 <= m < h <= 6:
                continue
            K = odd_depth(phi, n, d, x)
            if not K:
                continue
            # All differences are in half-totients. The first one vanishes.
            diff = [(phi[n+i]-phi[n+d+i])//2 for i in range(j+TERMS+1)]
            assert diff[0] == 0
            # tails[a] = 2^64 times the 64-term difference at n+a.
            tails = [0]*(j+1)
            tails[0] = sum(diff[i] << (TERMS-i) for i in range(1, TERMS+1))
            for a in range(j):
                tails[a+1] = 2*tails[a] - (diff[a+1] << TERMS) + diff[a+TERMS+1]
            # Bound 2^64 times the omitted tail by (n+d+a+66)/2.
            def upper(a):
                return 2*abs(tails[a]) + n+d+a+TERMS+2

            for b in range(1, j-m):
                A = j-m-b
                row = rows[b]
                row['legal'] += 1
                first = upper(0) <= x << (TERMS+1-b)
                second = upper(A) <= x << (TERMS+1-b-3)
                row['first'] += first
                row['second'] += second
                if not (first and second):
                    continue
                row['both'] += 1
                # V_A/2^m has denominator 2^(A+1+m).
                num = sum(diff[i] << (A-i) for i in range(A+1))
                mod = 1 << (A+1+m)
                # Direct check of the tail recurrence with the same end cutoff.
                long_num = sum(diff[i] << (A+TERMS-i)
                               for i in range(A+TERMS+1))
                assert long_num == (num << TERMS)+tails[A]
                if 16*abs(num % mod - mod//2) > mod:
                    row['outside'] += 1
                    examples.setdefault(b, (n, d, m, h, K, A, num % mod, mod,
                                            upper(0), upper(A)))
    for b, row in enumerate(rows):
        if row:
            yield (j, b, *(row[key] for key in fields),
                   *examples.get(b, (0,)*10))


if __name__ == '__main__':
    phi = array('I')
    assert phi.itemsize == 4
    phi.fromfile(sys.stdin.buffer, (1 << 26) + 2*720 + 65)
    fields = 'legal first second both outside'.split()
    print('j', 'b', *fields, *'n d m h K A num mod bound0 boundA'.split(), sep='\t')
    totals = Counter()
    for j in range(16, 25):
        for row in check(j, phi):
            print(*row, sep='\t')
            totals[row[1], 'both'] += row[5]
            totals[row[1], 'outside'] += row[6]
    print(totals, file=sys.stderr)
