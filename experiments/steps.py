"""Certify all 96 single-column comparisons for K=96,128,160.

With --fast, verify just the nine saved vectors and their lower bounds.
Requires python-flint. No search solver is needed.
"""
import argparse
import json
from pathlib import Path

from three import solve, totients


def verify(y, k, h, phi):
    assert len(y) == h and all(type(x) is int for x in y)
    # Directly sum the original weighted equation, without the projection.
    f = [sum(x*(phi[k+3+i+j]//2) for i, x in enumerate(y)) for j in range(k+1)]
    assert f[0] % 2
    assert sum(f[j] << (k-j) for j in range(1, k+1)) == 0
    return max(map(abs, y))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fast', action='store_true')
    fast = parser.parse_args().fast
    phi = totients(500)
    witnesses = {}
    for line in Path(__file__).with_name('step_vectors.jsonl').read_text().splitlines():
        obj = json.loads(line)
        k, h = obj['d'], obj['h']
        assert k in (96, 128, 160) and k//2 <= h <= 3*k//4
        witnesses[k,h] = verify(obj['y'], k, h, phi)
    assert len(witnesses) == 9
    print('depth width lower upper step_to_next_column')
    exact = 0
    for k in (96, 128, 160):
        bounds = {}
        for h in range(k//2, 3*k//4+1):
            if fast and (k,h) not in witnesses:
                continue
            low, high, _ = solve(k, h, phi, shift=3)['odd']
            if (k,h) in witnesses:
                high = min(high, witnesses[k,h])
                exact += low == high
            assert 0 < low <= high
            bounds[h] = low, high
        yes = no = 0
        for h, (low,high) in bounds.items():
            step = '-'
            if h+1 in bounds:
                l, u = bounds[h+1]
                if 5*low >= 6*u:
                    yes += 1
                    step = 'pass'
                else:
                    assert 5*high < 6*l
                    no += 1
                    step = 'fail'
            print(k, h, low, high, step)
        if not fast:
            assert yes+no == k//4
            print('#', k, 'pass', yes, 'fail', no, flush=True)
    assert exact == 8


if __name__ == '__main__':
    main()
