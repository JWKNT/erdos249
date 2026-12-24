"""Recompute both exact levels, parity and certified scores by trial division."""
import csv
from pathlib import Path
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


if __name__ == '__main__':
    with Path(__file__).with_name('equal_steps.tsv').open() as handle:
        reader = csv.reader(handle, delimiter='\t')
        next(reader)
        results = [check(row) for row in reader]
    assert [j for j, _ in results] == list(range(11, 25))
    print(f'{len(results)} rows verified at two depths. Best score and scale:')
    print(min((s, j) for j, s in results))
