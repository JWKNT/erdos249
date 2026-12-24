"""Check the 3-divisibility pattern and every midpoint independently of C++."""
import csv
from pathlib import Path

from check_unit_loops import a, check, future, phi


def tail32(n):
    v = future(n)
    # The C++ cutoff is >=100. Bound any disagreement at a 32-bit boundary.
    assert (v - ((n+102) << 28)) >> 96 == (v+n+130) >> 96
    return v >> 96


def verify(row):
    trial = check(row)
    steps = [tuple(map(int, t.split(':'))) for t in row['loop'].split(',')]
    primes = []
    defect = threshold = 0
    for edge, ((i, r), (h, _)) in enumerate(zip(steps, steps[1:]+steps[:1])):
        threshold = max(threshold, abs(tail32(i-r)-tail32(h-r)))
        for end, sign in ((i, 1), (h, -1)):
            bad = []
            for t in range(1, r+1):
                n = end-r+t
                defect += sign * (a(n) << (r-t))
                if a(n) % 3:
                    bad.append((n, t))
            if edge == 0:
                assert len(bad) == 1
                primes += bad
            else:
                assert not bad
    (p, t), (q, u) = primes
    assert p != q and (t-u) % 2
    assert p % 3 == q % 3 == 2 and phi(p) == p-1 and phi(q) == q-1
    assert defect % 3 and threshold == int(row['threshold32'])
    assert abs(tail32(int(row['e']))-tail32(int(row['f']))) == int(row['diff32'])
    return trial


if __name__ == '__main__':
    with Path(__file__).with_name('prime_loops.tsv').open() as f:
        trials = [verify(row) for row in csv.DictReader(f,delimiter='\t')]
    assert trials == [(j,k,r) for j in range(12,23)
                      for k in (0,j.bit_length()-1) for r in (2,4,j)]
    print(f'{len(trials)} two-prime loops, residues, midpoints and odd depths verified.')
