"""Search for coefficients in {-1, 0, 1} cancelling actual shifted totients.

This is a heuristic search. All outputs are checked with integer arithmetic.
Run e.g. `.venv/bin/python experiments/ternary.py 16 18 20` from erdos249.
Requires fpylll, cysignals and numpy. No files are written.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from fpylll import BKZ, LLL, IntegerMatrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from certificate import totients


def search(k, m, block, loops, width, penalty, seed):
    b = k + 3
    a = [v // 2 for v in totients(b + m - 1 + k)][b:]
    # With the identity on the left, each row records its own coefficients.
    rows = [[int(i == j) for j in range(m)] +
            [x << 16 for x in a[i + 1:i + k + 1]] for i in range(m)]
    if seed:
        np.random.default_rng(seed).shuffle(rows)
    lattice = IntegerMatrix.from_matrix(rows)
    LLL.reduction(lattice, delta=0.99)
    kernel = [list(row)[:m] for row in lattice if not any(list(row)[m:])]
    if not kernel:
        return None
    basis = IntegerMatrix.from_matrix(kernel)
    if block:
        BKZ.reduction(basis, BKZ.Param(block_size=min(block, len(kernel)),
                                      max_loops=loops))
    reduced = [list(row) for row in basis]

    # Enumerate a small sample of the lattice, including the reduced rows.
    def candidates():
        yield from reduced
        if width:
            yield from beam(np.array(reduced), width, penalty)

    best = None
    for row in candidates():
        if max(map(abs, row)) != 1:
            continue
        current = sum(x * v for x, v in zip(row, a))
        if current % 2 == 0:
            continue
        if any(sum(x * v for x, v in zip(row, a[j:])) for j in range(1, k + 1)):
            continue
        cost = sum(abs(v) * (b + i + k + 2) for i, v in enumerate(row))
        if best is None or cost < best["cost"]:
            best = dict(k=k, B=b, m=m, seed=seed, pairing=current, cost=cost,
                        y=row)
    return best


def beam(C, width, penalty):
    """Branch on two adjacent integers and retain promising projections."""
    d, m = C.shape
    Q, R = np.linalg.qr(C.T)
    Q, R = Q.T.copy().astype('f'), R.T.copy().astype('f')
    # V is the current physical vector projected orthogonally to the rows
    # still available. F gives its pending contributions along those rows.
    V = np.zeros((1, m), dtype='f')
    F = np.zeros((1, d), dtype='f')
    squared = np.zeros(1, dtype='f')
    for i in range(d - 1, -1, -1):
        c = -F[:, i] / R[i, i]
        near = np.rint(c)
        other = np.where(c < near, near - 1, near + 1)
        z = np.concatenate((near, other))
        delta = np.tile(F[:, i], 2) + z * R[i, i]
        V = np.tile(V, (2, 1)) + delta[:, None] * Q[i]
        squared = np.tile(squared, 2) + delta * delta
        if len(squared) > width:
            score = squared + penalty * np.sum(np.maximum(np.abs(V) - 1.2, 0.) ** 2, axis=1)
            take = np.argpartition(score, width)[:width]
            V, squared = V[take], squared[take]
            F = F[take % len(F), :i] + z[take, None] * R[i, :i]
        else:
            F = np.tile(F[:, :i], (2, 1)) + z[:, None] * R[i, :i]
    return np.rint(V[np.max(np.abs(V), axis=1) < 1.5]).astype(int).tolist()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('k', type=int, nargs='+')
    parser.add_argument('--m', type=int, help='number of columns, default 5*k')
    parser.add_argument('--block', type=int, default=26)
    parser.add_argument('--loops', type=int, default=6)
    parser.add_argument('--width', type=int, default=4096)
    parser.add_argument('--penalty', type=float, default=5.)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--trials', type=int, default=1)
    args = parser.parse_args()
    for k in args.k:
        for seed in range(args.seed, args.seed + args.trials):
            best = search(k, args.m or 5*k, args.block, args.loops, args.width,
                          args.penalty, seed)
            if best:
                print(json.dumps(best), flush=True)
                break
        else:
            print(json.dumps(dict(k=k, found=False)), flush=True)
