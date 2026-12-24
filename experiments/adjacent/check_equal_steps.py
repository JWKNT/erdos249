"""Recompute both exact levels, parity and certified scores by trial division."""
import csv
from pathlib import Path
from math import gcd
from collections import Counter
from check_cross_gain import a, label, phi, tail, valuation


def check(row):
    j, pairs, splits, half, target, i, k, K, b, common, upper = map(int, row)
    X = 1 << j
    assert pairs >= splits >= half >= target >= 1
    assert X <= i < k < 5*X//4 and 1 <= b <= j
    assert phi(i+1) == phi(k+1) == common
    assert K+4 <= i-K < k-K <= 2*K+2
    assert (i-K) % 4 == 3 and phi(i-K) == i-K-1
    assert (a(i-K)-a(k-K)) % 2 == 1
    truncated = abs(tail(i, 64)-tail(k, 64))
    assert upper == (truncated + X) << (j-b)
    assert j*upper < 1 << (64+j)
    for t in (0, 1):
        m = b+t
        assert valuation(label(i+t, m) - label(k+t, m)) == m-1
        fine = abs(tail(i+t, 128)-tail(k+t, 128))
        assert fine + X <= upper << (128+m-64-j)
    return j, upper / (1 << (64+j))


def read(suffix):
    with Path(__file__).with_name(f'equal_steps{suffix}.tsv').open() as handle:
        return [tuple(map(int, row)) for row in list(csv.reader(handle, delimiter='\t'))[1:]]


def check_hits(best, high, hits):
    assert len(hits) == len({(i, k) for j, i, k, m, K in hits})
    assert set(high) == {row[:4] for row in hits if row[3] > row[0]}
    assert Counter(j for j, i, k, m in high) == Counter({
        row[0]: row[1]-row[2] for row in best
    })
    assert Counter(j for j, i, k, m, K in hits if m <= j) == Counter({
        row[0]: row[4] for row in best
    })
    assert {(r[0], r[5], r[6], r[8], r[7]) for r in best} <= set(hits)
    later = []
    primitive = small = 0
    starts = set()
    for j, i, k, m, K in hits:
        X = 1 << j
        assert X <= i < k < 5*X//4 and 1 <= m <= j+5
        assert phi(i+1) == phi(k+1)
        g = gcd(i+1, k+1)
        u, v = (i+1)//g, (k+1)//g
        assert (phi(u) == phi(v)) == (gcd(g, u*v) == 1)
        primitive += (phi(u) == phi(v))
        small += (v <= 64)
        if phi(i+2) == phi(k+2):
            starts.add((j, i, k, m))
        if phi(i) == phi(k):
            starts.add((j, i-1, k-1, m-1))
        assert K+4 <= i-K < k-K <= 2*K+2
        assert (i-K) % 4 == 3 and phi(i-K) == i-K-1
        assert (a(i-K)-a(k-K)) % 2 == 1
        for t in (0, 1):
            b = m+t
            assert valuation(label(i+t, b)-label(k+t, b)) == b-1
            gap = abs(tail(i+t, 128)-tail(k+t, 128))
            assert j*(gap+X) < 1 << (128+b)
            if m > j and not t:
                later.append(((gap+X) / (1 << (128+m)), j, i, k, m, K))
    assert (primitive, small) == (1046, 16)
    runs = {(14, 16541, 16577, 5): 5538, (14, 18506, 19898, 7): 6643}
    assert starts == set(runs)
    for (j, i, k, m), K in runs.items():
        assert K+5 <= i-K < k-K <= 2*K+2
        assert (a(i-K)-a(k-K)) % 2 == 1
        for t in range(3):
            b = m+t
            assert valuation(label(i+t, b)-label(k+t, b)) == b-1
            gap = abs(tail(i+t, 128)-tail(k+t, 128))
            assert j*(gap+(1 << j)) < 1 << (128+b)
    print('Verified both three-depth runs and the common factor counts.')
    print(f'Checked both levels, errors and odd pairing on all {len(hits)} pairs.')
    print(f'{len(later)} later splits. Best later bound and witness:', min(later))


if __name__ == '__main__':
    best = read('')
    results = [check(row) for row in best]
    assert [j for j, _ in results] == list(range(11, 25))
    print(f'{len(results)} rows verified at two depths. Best score and scale:')
    print(min((s, j) for j, s in results))
    check_hits(best, read('_high'), read('_hits'))
