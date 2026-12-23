"""Collect exact odd witnesses, using numerical lattice reduction only for search."""
import argparse
import json
import math
from pathlib import Path
import sys
from time import perf_counter
from flint import fmpz_mat
from fpylll import BKZ, FPLLL, IntegerMatrix

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from certificate import totients


def problem(k, m, start=None):
    if start is None:
        start = k + 3
    a = [x // 2 for x in totients(start + m + k - 1)[start:]]
    return a[:m], [a[i+1:i+1+k] for i in range(m)]


def kernel(rows, scale):
    m = len(rows)
    reduced = fmpz_mat([[int(i == j) for i in range(m)] + [scale*x for x in row]
                        for j, row in enumerate(rows)]).lll()
    return [list(map(int,r[:m])) for r in reduced.tolist() if not any(r[m:])]


def stats(k, m, first, basis, method):
    candidates = []
    for z in basis:
        pairing = sum(x*y for x, y in zip(z, first))
        if pairing % 2:
            candidates.append((sum((2*k+5+i)*abs(x) for i,x in enumerate(z)),
                               max(map(abs,z)), abs(pairing), z if pairing>0 else [-x for x in z]))
    data = dict(method=method, count=len(basis), odd=len(candidates))
    if candidates:
        cost, height, pairing, z = min(candidates)
        data.update(cost=cost, height=height, pairing=pairing, y=z)
        cost, height, pairing, z = min(candidates, key=lambda r:(r[1],r[0]))
        if z != data['y']:
            data.update(peak_y=z, peak=height, peak_cost=cost)
    return data


def run(k, m, block, loops, scale):
    t = perf_counter()
    first, rows = problem(k, m)
    basis = kernel(rows, scale)
    if len(basis) != m-k:
        raise ValueError(f'only {len(basis)} kernel rows at k={k}, m={m}, increase scale')
    info = dict(k=k, m=m, start=k+3, scale=scale, trials=[])
    def record(method, basis):
        s = stats(k, m, first, basis, method)
        info['trials'].append(s)
        print(k, m, method, f"{s['odd']}/{s['count']}",
              s.get('peak',s.get('height')),s.get('cost'),round(perf_counter()-t,2),flush=True)
    record('LLL',basis)
    if block:
        FPLLL.set_random_seed(249)
        L = IntegerMatrix.from_matrix(basis)
        BKZ.reduction(L, BKZ.Param(block_size=min(block,len(basis)), max_loops=loops))
        basis = [list(r) for r in L]
        record(f'BKZ{block}x{loops}',basis)
    return info


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cases', nargs='+', help='k:m')
    ap.add_argument('--block',type=int,default=16)
    ap.add_argument('--loops',type=int,default=3)
    ap.add_argument('--scale',type=int,default=4096)
    ap.add_argument('--out',type=Path,default=ROOT/'runs')
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for case in args.cases:
        k,m=map(int,case.split(':'))
        info=run(k,m,args.block,args.loops,args.scale)
        (args.out/f'{k:03d}_{m:04d}.json').write_text(json.dumps(info)+'\n')
