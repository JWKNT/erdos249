"""Search for normalized totient pairings F_0=1 with exact future zeros.

The mode 'all' enforces every shift. Modes 'low' and 'high' impose
the two different residues of gap-residue.md. Search uses FLINT,
fpylll and NumPy. verify_unit.py checks outputs using only integers.
"""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

from flint import fmpz_mat
from fpylll import BKZ, FPLLL, IntegerMatrix
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from certificate import totients


def equations(k, m, u, g, mode):
    """Return a row per y variable, target, and optional relation in output."""
    a = [t//2 for t in totients(2*k+m+2)[k+3:]]
    exact = [j for j in range(k+1) if mode == 'all' or not u <= j <= g]
    rows = [[a[i+j] for j in exact] for i in range(m)]
    target = [1]+[0]*(len(exact)-1)
    modulus = []
    if mode != 'all':
        half = 1 << g
        for i, row in enumerate(rows):
            block = sum(a[i+j] << (g-j) for j in range(g+1))
            row.append((block+half) % (2*half)-half)
        target.append(half if mode == 'high' else 0)
        modulus = [0]*(len(target)-1)+[2*half]
    return rows, target, modulus


def affine_lattice(rows, target, modulus, seed, block, loops):
    """Embed t*target with a penalty to isolate t=0 rows and one t=1 row."""
    m, weight, scale = len(rows), 4096, 1 << 22
    order = np.random.default_rng(seed).permutation(m) if seed else range(m)
    base = [[int(i == j) for j in range(m)]+[0]+[scale*x for x in rows[i]]
            for i in order]
    if modulus:
        base.append([0]*(m+1)+[scale*x for x in modulus])
    base.append([0]*m+[weight]+[-scale*x for x in target])
    reduced = fmpz_mat(base).lll().tolist()
    homogeneous, particular = [], []
    for r in reduced:
        if any(r[m+1:]):
            continue
        v = list(map(int,r[:m]))
        t = int(r[m])//weight
        if t == 0:
            homogeneous.append(v)
        elif abs(t) == 1:
            particular.append([x*t for x in v])
    if not particular or len(homogeneous) != m-len(target)+bool(modulus):
        raise ValueError('incomplete affine reduction')
    if block:
        FPLLL.set_random_seed(249+seed)
        basis = IntegerMatrix.from_matrix(homogeneous)
        BKZ.reduction(basis, BKZ.Param(block_size=min(block,len(homogeneous)),
                                      max_loops=loops))
        homogeneous = [list(r) for r in basis]
    return np.array(homogeneous,dtype=float), np.array(particular[0],dtype=float)


def ternary_loss(values, remaining, beta, tau, eta):
    """Lookup a smooth preference for 0, 1 or -1 at each coordinate."""
    x = np.arange(256)[:, None]/64
    h = np.maximum(.035, remaining+eta)
    density = np.exp(-x*x/(2*tau*h))
    for sign in (-1, 1):
        density += np.exp((1-(x+sign)**2/h)/(2*tau))
    table = -2*tau*beta*np.log(density/density[0])
    index = np.minimum(255, (64*np.abs(values)+.5).astype(int))
    return table[index, np.arange(values.shape[1])].sum(axis=1)


def beam(basis, start, width, aim, penalty, ternary=None):
    """Explore the two nearest branches and penalize projected overshoots."""
    d, m = basis.shape
    q, r = np.linalg.qr(basis.T)
    q, r = q.T.copy(), r.T.copy()
    available = np.maximum(0.,np.cumsum(q*q,axis=0)-q*q)
    f = (q @ start).reshape(1,d)
    v = start - f @ q
    sq = np.sum(v*v, axis=1)
    for i in reversed(range(d)):
        a = -f[:,i]/r[i,i]
        n = np.rint(a)
        z = np.concatenate((n,np.where(a<n,n-1,n+1)))
        step = np.tile(f[:,i],2)+z*r[i,i]
        v = np.tile(v,(2,1))+step[:,None]*q[i]
        sq = np.tile(sq,2)+step**2
        if len(sq)>width:
            if ternary:
                score = sq+ternary_loss(v, available[i], *ternary)
            else:
                over = np.maximum(0.,np.abs(v)-aim)
                score = sq+np.sum(over**2*(penalty/(.01+available[i])),axis=1)
            idx = np.argpartition(score,width)[:width]
            v, sq = v[idx], sq[idx]
            f = f[idx % len(f),:i]+z[idx,None]*r[i,:i]
        else:
            f = np.tile(f[:,:i],(2,1))+z[:,None]*r[i,:i]
    return np.rint(v).astype(np.int64)


def search(k, m, u, g, mode, seed=0, block=18, loops=3, width=512, ternary=None):
    if not (1 <= u <= g < k or mode == 'all') or k<1 or m<=k+1:
        raise ValueError('invalid dimensions')
    if mode=='all':
        u,g=1,0
    rows, target, modulus = equations(k,m,u,g,mode)
    basis, start = affine_lattice(rows,target,modulus,seed,block,loops)
    weights = np.arange(2*k+5,2*k+5+m)
    best = None
    for ratio in ((0.,1.) if ternary else (0.,.66,.44)):
        if ratio and (width<=1 or best[0]==1):
            break
        aim = max(1.,ratio*best[0]) if ratio else 1.
        results = beam(basis,start,width if ratio else 1,aim,5.,ternary)
        peaks = np.max(np.abs(results),axis=1)
        costs = np.abs(results) @ weights
        i = np.lexsort((costs,peaks))[0]
        candidate = (int(peaks[i]),int(costs[i]),results[i].tolist())
        if best is None or candidate<best:
            best = candidate
    height,cost,y = best
    for j,t in enumerate(target):
        delta = sum(v*row[j] for v,row in zip(y,rows))-t
        if delta and (not modulus or not modulus[j] or delta % modulus[j]):
            raise ArithmeticError('inexact candidate')
    return dict(k=k,m=m,B=k+3,u=u,g=g,mode=mode,height=height,cost=cost,y=y)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('cases',nargs='+',help='K:M or K:M:u:g')
    ap.add_argument('--seed',type=int,default=0)
    ap.add_argument('--block',type=int,default=18)
    ap.add_argument('--loops',type=int,default=3)
    ap.add_argument('--width',type=int,default=512)
    ap.add_argument('--ternary', type=float, nargs=3, metavar=('BETA','TAU','ETA'),
                    help='prefer ternary digits during beam search')
    ap.add_argument('--out',type=Path,default=HERE/'unit')
    args=ap.parse_args()
    if args.ternary and not (args.ternary[0]>0 and .1<=args.ternary[1]<=5
                             and args.ternary[2]>=0):
        ap.error('ternary scoring needs beta > 0, tau in [0.1, 5] and eta >= 0')
    args.out.mkdir(exist_ok=True,parents=True)
    for case in args.cases:
        params=list(map(int,case.split(':')))
        k,m=params[:2]
        u,g=(params[2:] or [1,0])
        for mode in (('low','high') if g else ('all',)):
            row=search(k,m,u,g,mode,args.seed,args.block,args.loops,args.width,args.ternary)
            path=args.out/f'{k:03d}_{m:04d}_{u:03d}_{g:03d}_{mode}.json'
            print(case,mode,row['height'],row['cost'],flush=True)
            if path.exists():
                prev=json.loads(path.read_text())
                if (prev['height'],prev['cost'])<=(row['height'],row['cost']):
                    continue
            row.update(seed=args.seed,block=args.block,loops=args.loops,width=args.width)
            if args.ternary:
                row['ternary']=args.ternary
            path.write_text(json.dumps(row)+'\n')


if __name__=='__main__':
    main()
