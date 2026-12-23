"""Exact bounds for the largest normalized totient tail, with elementary pruning."""
from fractions import Fraction
from math import isqrt,prod
import sys

def bound(r):
    primes=[p for p in range(2,r+1) if all(p%d for d in range(2,isqrt(p)+1))]
    factors=[prod(q for q in primes if q>p) for p in primes]
    lower=[prod(q-1 for q in primes if q>p) for p in primes]
    def search(i,w):
        if i==len(primes): return sum(w),()
        p=primes[i]
        losses=[sum(w[a::p]) for a in range(p)]
        best=min(losses)
        ans=[]
        for a,j in enumerate(losses):
            if j*lower[i]>best*factors[i]:continue
            nw=[v*p for v in w]
            for k in range(a,r,p):nw[k]-=w[k]
            t,opt=search(i+1,nw)
            ans.append((t,((p,a+1),)+opt))
        return max(ans)
    w=[1<<(r-j) for j in range(1,r+1)]
    m,out=search(0,w)
    return Fraction(m,prod(primes)<<r),out

if __name__=='__main__':
    r=int(sys.argv[1]) if len(sys.argv)>1 else 64
    m,opt=bound(r)
    print('First hits',opt)
    print('Lower bound',m)
    hi=m+Fraction(1,2**r)
    for label,a,b in [('B',m,hi),('1/(3B)',1/(3*hi),1/(3*m))]:
        print(label,'enclosed, units 1e-20',int(10**20*a),1+int(10**20*b))
