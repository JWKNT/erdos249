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


def high_pairs():
    from collections import Counter
    with Path(__file__).with_name('equal_steps_high.tsv').open() as handle:
        high = list(csv.DictReader(handle, delimiter='\t'))
    with Path(__file__).with_name('equal_steps.tsv').open() as handle:
        counts = {int(row['logX']): int(row['pairs'])-int(row['splits'])
                  for row in csv.DictReader(handle, delimiter='\t')}
    assert Counter(int(row['logX']) for row in high) == Counter(counts)
    assert len({(row['i'], row['k']) for row in high}) == len(high)
    scores = []
    for row in high:
        j, i, k, m = (int(row[key]) for key in ('logX', 'i', 'k', 'level'))
        X = 1 << j
        assert X <= i < k < 5*X//4 and j < m <= 64
        assert phi(i+1) == phi(k+1)
        K = (k+2)//3
        while K+4 <= i-K:
            if (i-K) % 4 == 3 and phi(i-K) == i-K-1 and a(k-K) % 2 == 0:
                break
            K += 1
        assert K+4 <= i-K < k-K <= 2*K+2
        for t in (0, 1):
            assert valuation(label(i+t, 64+t)-label(k+t, 64+t)) == m-1+t
        gap = abs(tail(i, 128)-tail(k, 128))
        good = j*(gap+X) < 1 << (128+m)
        assert good or j*(gap-X) >= 1 << (128+m)
        scores.append(((gap+X) / (1 << (128+m)), good, j, i, k, m, K))
    print(f'{len(high)} later splits verified, {sum(x[1] for x in scores)} below 1/j.')
    print('Best later split:', min(scores))


if __name__ == '__main__':
    high_pairs()
