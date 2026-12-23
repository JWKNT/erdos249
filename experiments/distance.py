"""Certify the minimum real carry residual divided by K on the 3K profiles.

From the project root, verify with Python's standard library:
    python3 experiments/distance.py
To regenerate the two files (only the search needs NumPy):
    .venv/bin/python experiments/distance.py --search > experiments/distance.jsonl
    python3 experiments/distance.py > experiments/distance.txt

Each record stores integer vectors v and c, both scaled by 2^36.  The predictor
uses v / 2^36.  The lower bound uses the combination c of profile rows, whose
overall scale cancels.  Its kernel membership is checked directly.
"""
import argparse
import json
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE, SHIFTS, PLACES = 1 << 36, 96, 15
TAIL = 1 << SHIFTS
UNIT = 10 ** PLACES


@lru_cache(maxsize=None)
def phi(n):
    return sum(gcd(n, j) == 1 for j in range(1, n + 1))


def problem(k):
    # A has one observation per row, the transpose of the future-row matrix.
    matrix, bounds = [], []
    for n in range(k + 3, 4 * k + 3):
        matrix.append([phi(n + j) // 2 for j in range(1, k + 1)])
        h = n + k
        lo = sum(phi(h + j) << (SHIFTS - j) for j in range(1, SHIFTS + 1))
        # TAIL times the omitted tail is between 0 and sum (h+96+j)/2^j.
        bounds.append((lo, lo + h + SHIFTS + 2))
    return matrix, bounds


def search(k, rows, matrix, bounds):
    import numpy as np

    a = np.asarray(matrix, dtype=float)
    t = np.array([lo / TAIL for lo, hi in bounds])
    v = np.linalg.lstsq(a, t, rcond=None)[0]
    c = np.linalg.lstsq(np.asarray(rows, dtype=float).T, t - a @ v, rcond=None)[0]
    return dict(k=k, v=[round(float(x) * SCALE) for x in v],
                c=[round(float(x) * SCALE) for x in c])


def integers(v, length):
    return isinstance(v, list) and len(v) == length and all(type(x) is int for x in v)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def verify(k, rows, matrix, bounds, cert):
    v, c = cert['v'], cert['c']
    if (type(cert['k']) is not int or cert['k'] != k
            or not integers(v, k) or not integers(c, 2 * k)):
        raise ValueError(f'invalid certificate for K={k}')

    y = [dot(c, column) for column in zip(*rows)]
    if any(dot(y, column) for column in zip(*matrix)):
        raise ValueError(f'failed kernel check at K={k}')

    # For every real predictor, <y,G> = <y,T>. Minimize the latter over
    # the tail intervals and apply Cauchy-Schwarz to obtain the lower bound.
    pairing = sum(x * (lo if x >= 0 else hi) for x, (lo, hi) in zip(y, bounds))
    if pairing <= 0:
        raise ValueError(f'no positive lower bound at K={k}')
    # For this particular predictor, maximize each squared residual.
    error = 0
    for row, (lo, hi) in zip(matrix, bounds):
        prediction = dot(row, v) * (TAIL // SCALE)
        error += max((lo - prediction) ** 2, (hi - prediction) ** 2)

    # Outward rounding of square roots, in units of 10^(-PLACES).
    denom = (TAIL * k) ** 2
    lower = isqrt((UNIT * pairing) ** 2 // (denom * dot(y, y)))
    upper = 1 + isqrt((UNIT ** 2 * error - 1) // denom)
    if not 0 <= upper - lower <= UNIT // 10 ** 12:
        raise ValueError(f'insufficient precision at K={k}')
    return lower, upper


def decimal(x):
    return f'{x // UNIT}.{x % UNIT:0{PLACES}d}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--search', action='store_true', help='emit new JSONL certificates')
    args = parser.parse_args()
    if not args.search:
        records = iter((ROOT / 'distance.jsonl').read_text().splitlines())
        print('  K    m    certified interval for min ||G||_2 / K')
    seen = set()
    for path in sorted((ROOT / 'profiles').glob('*.json')):
        profile = json.loads(path.read_text())
        k, m, rows = profile['k'], profile['m'], profile['rows']
        if m != 3 * k:
            continue
        if (type(k) is not int or type(m) is not int or k < 1 or k in seen
                or len(rows) != 2 * k or not all(integers(row, m) for row in rows)):
            raise ValueError(f'invalid or duplicate profile in {path}')
        seen.add(k)
        matrix, bounds = problem(k)
        if args.search:
            cert = search(k, rows, matrix, bounds)
        else:
            line = next(records, None)
            if line is None:
                raise ValueError(f'missing certificate for K={k}')
            cert = json.loads(line)
        lo, hi = verify(k, rows, matrix, bounds, cert)
        if args.search:
            print(json.dumps(cert, separators=(',', ':')))
        else:
            print(f'{k:3}  {m:3}    [{decimal(lo)}, {decimal(hi)}]')
    if not seen or (not args.search and next(records, None) is not None):
        raise ValueError('profile and certificate counts do not match')


if __name__ == '__main__':
    main()
