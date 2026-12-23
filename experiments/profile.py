"""Search for short vectors that jointly certify every parity direction."""
import argparse
import json
from time import perf_counter
import numpy as np
from fpylll import BKZ, IntegerMatrix, FPLLL
from reduce import ROOT, kernel, problem
from beam import explore
from verify import independent


def produce(k,m,scale,block,loops,width):
    t=perf_counter()
    first, rows = problem(k,m)
    basis = kernel(rows,scale)
    if len(basis) != m-k:
        raise ValueError('incomplete kernel, increase scale')
    FPLLL.set_random_seed(249)
    L = IntegerMatrix.from_matrix(basis)
    BKZ.reduction(L, BKZ.Param(block_size=min(block,len(basis)),max_loops=loops))
    M = np.array([list(r) for r in L],dtype=np.int64)
    heights = np.max(np.abs(M),axis=1)
    print('reduced',k,min(heights),max(heights),round(perf_counter()-t,2),flush=True)
    candidates = M.tolist()
    for frac in (.50,.67,.85):
        samples = explore(M,width,max(1.2,frac*np.median(heights)),None)
        # Filter rounded projections before a final independent verification.
        samples = samples[np.all(samples @ rows == 0,axis=1)]
        candidates.extend(samples.tolist())
    def key(row):
        return (max(map(abs,row)),sum((2*k+5+i)*abs(x) for i,x in enumerate(row)))
    candidates.sort(key=key)
    selected = list(independent(candidates))
    assert len(selected) == m-k
    out = ROOT / 'profiles'
    out.mkdir(exist_ok=True)
    path = out/f'{k:03d}_{m:04d}.json'
    with path.open('w') as f:
        f.write('{"k":%d, "m":%d, "scale":%d, "block":%d, "loops":%d, "width":%d, "rows":[\n' %
                (k,m,scale,block,loops,width))
        f.write(',\n'.join(json.dumps(r,separators=(',',':')) for r in selected))
        f.write(']}\n')
    odd = [r for r in selected if sum(x*y for x,y in zip(r,first))%2]
    print('selected',k,key(selected[0])[0],key(selected[-1])[0],len(odd),key(odd[0]),round(perf_counter()-t,2),flush=True)


if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cases',nargs='+',help='k:m')
    ap.add_argument('--scale',type=int,default=65536)
    ap.add_argument('--block',type=int,default=32)
    ap.add_argument('--loops',type=int,default=10)
    ap.add_argument('--width',type=int,default=4096)
    args=ap.parse_args()
    for case in args.cases:
        k,m = map(int,case.split(':'))
        produce(k,m,args.scale,args.block,args.loops,args.width)
