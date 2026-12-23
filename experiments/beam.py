"""Heuristic search for small peak height or low weighted cost in the odd coset."""
from argparse import ArgumentParser
import json
from time import perf_counter

import numpy as np
from fpylll import BKZ, FPLLL, IntegerMatrix
from reduce import ROOT, problem, kernel, stats


def explore(rows, width, height, weights):
    """Partial nearest-plane enumeration, scored after orthogonal projection."""
    d, m = rows.shape
    Q, R = np.linalg.qr(rows.T)
    Q, R = Q.T.copy().astype('f'), R.T.copy().astype('f')
    W = np.zeros((1, m), dtype='f')
    G = np.zeros((1, d), dtype='f')
    norm = np.zeros(1, dtype='f')
    for i in reversed(range(d)):
        c = -G[:, i] / R[i, i]
        near = np.rint(c)
        z = np.concatenate((near, np.where(c < near, near-1, near+1)))
        step = np.tile(G[:, i], 2) + z * R[i, i]
        W = np.tile(W, (2, 1)) + step[:, None] * Q[i]
        norm = np.tile(norm, 2) + step * step
        if len(W) > width:
            if height:
                over = np.maximum(np.abs(W) - height, 0.)
                score = norm + 24 * np.sum(over**2, axis=1)
            else:
                score = np.sum(weights * np.abs(W), axis=1)
            take = np.argpartition(score, width)[:width]
            W, norm = W[take], norm[take]
            G = G[take % len(G), :i] + z[take,None] * R[i,:i]
        else:
            G = np.tile(G[:, :i], (2, 1)) + z[:,None] * R[i,:i]
    return np.rint(W).astype(np.int64)


def run(k, m, block, loops, width, scale):
    t = perf_counter()
    first, rows = problem(k, m)
    basis = kernel(rows, scale)
    if len(basis) != m-k:
        raise ValueError('increase scale')
    print('kernel', k, m, round(perf_counter()-t,2),flush=True)
    FPLLL.set_random_seed(249)
    L = IntegerMatrix.from_matrix(basis)
    BKZ.reduction(L, BKZ.Param(block_size=min(block,len(basis)),max_loops=loops))
    basis = np.array([list(r) for r in L],dtype=np.int64)
    label = f'BKZ{block}x{loops}'
    trial = stats(k,m,first,basis.tolist(),label)
    h = trial.get('peak', trial['height'])
    print(k, label, h,trial['cost'], round(perf_counter()-t,2),flush=True)
    weights = np.arange(2*k+5,2*k+5+m,dtype='f')
    data = dict(k=k, m=m, start=k+3, scale=scale, trials=[trial])
    for target in (max(1.2,0.60*h), max(1.2,0.84*h), 0):
        w = explore(basis,width,target,weights)
        w = w[(w @ first)%2 == 1]
        if not len(w):
            continue
        # Exact cancellation is checked again with Python integers in verify.py.
        w = w[np.max(np.abs(w @ rows),axis=1)==0]
        s = stats(k,m,first,w.tolist(),f'beam {width} target {target:.2f}')
        if 'cost' in s:
            data['trials'].append(s)
            print(k, target, s.get('peak',s['height']),s['cost'],round(perf_counter()-t,2),flush=True)
    out = ROOT / 'beam'
    out.mkdir(exist_ok=True)
    (out/f'{k:03d}_{m:04d}.json').write_text(json.dumps(data)+'\n')


if __name__ == '__main__':
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('cases',nargs='+',help='k:m')
    ap.add_argument('--width',type=int,default=2048)
    ap.add_argument('--block',type=int,default=32)
    ap.add_argument('--loops',type=int,default=10)
    ap.add_argument('--scale',type=int,default=65536)
    args=ap.parse_args()
    for case in args.cases:
        k,m=map(int,case.split(':'))
        run(k,m,args.block,args.loops,args.width,args.scale)
