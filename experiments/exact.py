"""Prove minimum peak heights on specified finite intervals by exact enumeration.

Only python-flint is needed for basis construction. The enumeration itself
uses integer and rational arithmetic. See experiments/README.md.
"""
import argparse
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
import sys
from flint import fmpz_mat as Matrix

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from certificate import totients


def full_basis(k, m):
    start = k + 3
    a = [n//2 for n in totients(start+m+k-1)[start:]]
    rows = [a[i+1:i+k+1] for i in range(m)]
    A = Matrix(rows)
    H, T = A.hnf(transform=True)
    if H != T*A or abs(T.det()) != 1 or H.rank()!=k or any(H.entries()[k*k:]):
        raise ValueError('bad transform or deficient rank')
    L = Matrix(T.tolist()[k:])
    reduced, U = L.lll(transform=True)
    if abs(U.det()) != 1 or U*L != reduced:
        raise ValueError('reduction lost a direction')
    G = reduced*reduced.transpose()
    return a[:m], [list(map(int,r)) for r in reduced.tolist()], G


def decompose(G):
    """Return scaled Gram-Schmidt coefficients and leading Gram determinants."""
    d = G.nrows()
    mu = [[Fraction(0)]*d for _ in range(d)]
    lengths = []
    for i in range(d):
        for j in range(i+1):
            v = int(G[i,j])-sum(mu[i][h]*mu[j][h]*lengths[h] for h in range(j))
            if i == j:
                if v <= 0:
                    raise ValueError('basis is dependent')
                lengths.append(Fraction(v))
                mu[i][i] = Fraction(1)
            else:
                mu[i][j] = v / lengths[j]
    # Delta[i] is the determinant of the first i rows' Gram matrix.
    delta = [1]
    for v in lengths:
        product = delta[-1]*v
        if product.denominator != 1:
            raise ArithmeticError("nonintegral Gram determinant")
        delta.append(int(product))
    weights = []
    for i in range(d):
        col = [mu[j][i]*delta[i+1] for j in range(i+1,d)]
        if any(x.denominator != 1 for x in col):
            raise ArithmeticError("nonintegral Gram cofactor")
        weights.append(list(map(int,col)))
    return weights, delta


def minimum(k,m):
    return minimum_basis(k, m, *full_basis(k, m))


def minimum_basis(k, m, a, rows, G):
    """Minimize peak height in an integer kernel with odd pairing against a."""
    d = len(rows)
    odd = [sum(x*y for x,y in zip(row,a)) % 2 for row in rows]
    if not any(odd):
        return dict(k=k,m=m,minimum=None)
    def quality(row):
        return max(map(abs,row)),sum(map(abs,row))
    best = min((r for r,p in zip(rows,odd) if p), key=quality)
    height = quality(best)[0]
    weights, delta = decompose(G)
    z = [0]*d
    visited = 0

    def visit(i,used,parity,empty):
        nonlocal height,best,visited
        visited += 1
        # used / delta[i+1] is the sum of squared projections already fixed.
        v = delta[i+1]
        available = m*(height-1)**2*v - used
        if available < 0 or height == 1:
            return
        if i < 0:
            if parity:
                y = [sum(x*c for x,c in zip(col,z)) for col in zip(*rows)]
                peak = max(map(abs,y))
                if peak < height:
                    height,best = peak,y
            return
        u = sum(x*y for x,y in zip(weights[i],z[i+1:]))
        radius = isqrt(available*delta[i])
        low = -((radius+u)//v)
        high = (radius-u)//v
        # Identify a vector and its negative by requiring the highest
        # nonzero coordinate to be positive.
        if empty:
            low = max(low,0)
        for t in range(low,high+1):
            if not i and (parity+odd[i]*t)%2 == 0:
                continue
            z[i] = t
            next_used, remainder = divmod(used*delta[i]+(u+t*v)**2, v)
            if remainder:
                raise ArithmeticError("nonintegral scaled projection")
            visit(i-1,next_used,(parity+odd[i]*t)%2,empty and t==0)
    visit(d-1,0,0,True)
    return dict(k=k,m=m,minimum=height,visited=visited,y=best)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cases',nargs='+',help='depth:columns')
    args = ap.parse_args()
    for case in args.cases or [f'{k}:{2*k}' for k in range(2,21)]:
        k,m = map(int,case.split(':'))
        print(json.dumps(minimum(k,m)),flush=True)
