"""Certify all 96 single-column comparisons for K=96,128,160.

With --fast, verify just the nine saved vectors and their lower bounds.
Requires python-flint. No search solver is needed.
"""
import argparse
from collections import deque
import json
from pathlib import Path

from three import basis, cross, dot, gauge, planes, solve, totients, triples


def verify(y, k, h, phi):
    assert len(y) == h and all(type(x) is int for x in y)
    # Directly sum the original weighted equation, without the projection.
    f = [sum(x*(phi[k+3+i+j]//2) for i, x in enumerate(y)) for j in range(k+1)]
    assert f[0] % 2
    assert sum(f[j] << (k-j) for j in range(1, k+1)) == 0
    return max(map(abs, y))


def best_score(u, scores, height):
    """Maximize a linear score at a fixed integer binary moment."""
    dp = {0: 0}
    for i, w in enumerate(scores):
        bit = (u >> i) & 1
        # x gives incoming quotient (u >> i) + x. For outgoing state t
        # the digit is bit + x - 2*t. Take sliding interval maxima in x.
        window = deque()
        items = iter(dp.items())
        pair = next(items, None)
        new = {}
        for t in range(-height, height+1):
            center = 2*t-bit
            while pair is not None and pair[0] <= center+height:
                x, old = pair
                val = old+w*x
                while window and window[-1][1] <= val:
                    window.pop()
                window.append((x, val))
                pair = next(items, None)
            while window and window[0][0] < center-height:
                window.popleft()
            if window:
                new[t] = window[0][1]-w*center
        dp = new
    return dp.get(-(u >> len(scores)))


def exclude_433(phi, stats):
    """Rule out all integer lifts at the rounded real optimum."""
    a, w, z = triples(96, 69, phi, shift=3)
    b, _, _ = basis(a, w, z, 96)
    assert abs(cross(*b.tolist())[2]) == 1
    faces = planes(z)
    seen = 0
    for v in stats['odd_triples']:
        r = gauge(v, faces)
        if r > 433:
            continue
        seen += 1
        assert 432 < r <= 433
        assert r.numerator == 80484582627417718784667114
        assert r.denominator == 185955305074034276372713
        n = next(n for n, width in faces if abs(dot(n, v)) == width*r)
        if dot(n, v) < 0:
            n = tuple(-x for x in n)
        best = best_score(v[0], [dot(col, n) for col in z], 433)
        assert best == 724213675120386208247389242
        assert best < dot(n, v) == 724361243646759469062004026
    assert seen == 1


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
            special = (k, h) == (96, 69)
            stats = solve(k, h, phi, track=special, shift=3)
            low, high, _ = stats['odd']
            if special:
                assert low == 433
                exclude_433(phi, stats)
                low = 434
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
    assert exact == 9


if __name__ == '__main__':
    main()
