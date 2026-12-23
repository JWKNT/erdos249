"""Check the two exceptional minimum widths and the complete 50..5000 scan.

Run python3 -B experiments/outliers/scan.py from erdos249.
Use --rebuild to regenerate only these two vectors before verification.
"""
import argparse
import json
from pathlib import Path
from random import Random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import minwidth as mw
import scalar

RECORDS = {2149: 2119, 4281: 4250}


def construct(k, m):
    """Run the existing scalar search on moments from the wider exact bound."""
    a = [x//2 for x in scalar.totients(2*k+m+2)[k+3:]]
    Q, D, weights = mw.finite_data(a, k, m)
    T = ((mw.C << k)-mw.P) << mw.PREC
    slack = (mw.C+mw.P)*m
    radius = D*(sum(map(abs, weights))+slack)//T
    tails = [0]*len(a)
    for i in range(len(a)-2, -1, -1):
        tails[i] = ((a[i+1] << scalar.PREC)+tails[i+1]) >> 1
    rng = Random(249)
    for u, r in mw.rectangle(k, m, Q, D, radius):
        if u.bit_length() != m:
            continue
        residual = (r << (k+scalar.PREC))//D
        result = scalar.boundary_digits(k, u, residual, tails)
        if result is None:
            continue
        y, x, z = result
        for trial in range(25):
            edges = scalar.switches(y, a, k, rng)
            chosen = scalar.repair(x, z, edges, rng, k, trial)
            if chosen is None:
                continue
            for i in chosen:
                y[i], y[i+1] = -y[i], y[i+1]+y[i]
            f, W = scalar.pairing(k, a, y)
            if W or not f % 2 or max(map(abs, y)) != 1:
                raise ArithmeticError(f'invalid construction at {k}')
            cost = sum(abs(s)*(2*k+5+i) for i, s in enumerate(y))
            record = dict(k=k, B=k+3, m=m, pairing=f, cost=cost, y=y)
            (HERE/f'{k}.json').write_text(json.dumps(record)+'\n')
            return
    raise RuntimeError(f'failed to regenerate {k}')


def cutoff(k):
    """Largest width giving K-m >= 31 OR 2**(K-m)/K**2 >= 2**31/4281**2."""
    return k-31 + max(0, (4281**2//k**2).bit_length()-1)


def scan():
    # Prefix[n] is the numerator of the normalized sum from index 3
    # through n with the last term in the units place.
    phi = mw.totients(3*5000+2)
    prefix = [0]*len(phi)
    for n in range(3, len(phi)):
        prefix[n] = 2*prefix[n-1]+phi[n]//2
    coarse = tested = 0
    for k in range(50, 5001):
        m = cutoff(k)
        if k in RECORDS:
            if m != RECORDS[k]:
                raise ArithmeticError('incorrect record cutoff')
            continue  # Independently verified at m and excluded at m-1.
        D = 1 << (k+m-1)
        Q = prefix[2*k+m+2] % (2*D)
        # Each finite s_{i+k} is bounded by (2*k+m+2)/2.
        radius = (D*m*(2*k+m+2)) >> (k+1)
        if next(mw.rectangle(k, m, Q, D, radius), None) is None:
            continue
        coarse += 1
        a = [x//2 for x in phi[k+3:2*k+m+3]]
        tested += mw.exclude(k, m, a)
    print(f'Excluded all {5000-50+1-len(RECORDS)} other depths, '
          f'{coarse} needed the sharper bound, {tested} reached the digit test.')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--rebuild', action='store_true')
    ap.add_argument('--records-only', action='store_true')
    args = ap.parse_args()
    for k, m in RECORDS.items():
        if args.rebuild:
            construct(k, m)
        k0, m0, _ = mw.verify(HERE/f'{k}.json')
        if (k0, m0) != (k, m):
            raise ValueError('record mismatch')
        print(f'K={k}  minimum m={m}  K-m={k-m}  normalized={2**(k-m)}/{k*k}',
              flush=True)
    if not args.records_only:
        scan()


if __name__ == '__main__':
    main()
