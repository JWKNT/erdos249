"""Exact finite minimum of shifted totient tails, with a common terminal cutoff."""
import argparse
from bisect import bisect_left
import json
from math import isqrt
from fractions import Fraction
from statistics import quantiles

MODULI = (1, 3, 5)


def primes(limit):
    a = bytearray(b'\1')*(limit+1)
    a[:2] = b'\0\0'
    for p in range(2, isqrt(limit)+1):
        if a[p]:
            a[p*p::p] = bytes((limit - p*p)//p + 1)
    return [p for p in range(2, limit+1) if a[p]]


def columns(r, length, ps):
    # phi[j] = phi(r+j). Divide out all powers for each distinct prime.
    phi = list(range(r, r+length+1))
    left = phi.copy()
    for p in ps:
        if p*p > r+length:
            break
        for j in range((-r) % p, length+1, p):
            phi[j] -= phi[j]//p
            while left[j] % p == 0:
                left[j] //= p
    for j, p in enumerate(left):
        if p > 1:
            phi[j] -= phi[j]//p
    v = [0]*length
    t = 0
    for j in range(length, 0, -1):
        t += phi[j] << (length-j)
        v[j-1] = t << (j-1)
    return v


def digits(code, h):
    y = []
    for _ in range(h):
        code, digit = divmod(code+1, 3)
        y.append(digit-1)
    assert code == 0
    return y


def half(v, start, stop):
    # Triples are the weighted sum, binary moment, and balanced ternary code.
    terms = [(0, 0, 0)]
    for i in range(start, stop):
        vi, ui, ci = v[i], 1 << i, 3**i
        pos = [(a+vi, b+ui, c+ci) for a,b,c in terms]
        yield i+1, pos
        if i+1 < stop:
            terms += pos + [(-a,-b,-c) for a,b,c in pos]


def search(v, top):
    cut = top//2
    best = {q: None for q in MODULI}
    low = [(0,0,0)]
    for h, pos in half(v, 0, cut):
        for q in MODULI:
            candidate = min(((abs(a),b,c) for a,b,c in pos if b%q == 0),
                            default=None)
            if candidate and (best[q] is None or candidate < best[q]):
                best[q] = candidate
        low += pos + [(-a,-b,-c) for a,b,c in pos]
        yield h, best.copy()
    low.sort()
    tables = {}
    for q in MODULI:
        groups = [[] for _ in range(q)]
        for row in low:
            groups[row[1]%q].append(row)
        tables[q] = [([x[0] for x in group], group) for group in groups]
    for h, pos in half(v, cut, top):
        for q in MODULI:
            groups = tables[q]
            answer = best[q]
            for a,b,c in pos:
                keys, group = groups[-b%q]
                j = bisect_left(keys, -a)
                if j < len(group):
                    x,y,z = group[j]
                    if a+x < answer[0]:
                        answer = (a+x,b+y,c+z)
                if j:
                    x,y,z = group[j-1]
                    if -a-x < answer[0]:
                        answer = (-a-x,b+y,c+z)
            best[q] = answer
        yield h, best.copy()


def run(r, top, precision, ps):
    length = top-1+precision
    v = columns(r,length,ps)
    denominator = r << length
    err_num = ((1 << top)-1)*(r+length+2)
    for h, answers in search(v,top):
        for q, item in answers.items():
            if item is None:
                continue
            num,u,code = item
            y = digits(code,h)
            assert u > 0 and u%q == 0 and sum(t<<i for i,t in enumerate(y)) == u
            assert abs(sum(x*t for x,t in zip(v,y))) == num
            yield dict(r=r,h=h,q=q,num=num,den=denominator,err_num=err_num,u=u,y=y)


def self_test():
    from itertools import product
    from math import gcd
    r, length = 201, 32
    v = columns(r,length,primes(isqrt(r+length)))
    phi = [sum(gcd(i,j) == 1 for j in range(1,i+1)) for i in range(r,r+length+1)]
    for i in range(len(v)):
        assert v[i] == sum(phi[j] << (length-j+i) for j in range(i+1,length+1))
    for h, answers in search(v,9):
        scores = {q:None for q in MODULI}
        for y in product((-1,0,1), repeat=h):
            u = sum(x<<i for i,x in enumerate(y))
            if u <= 0:
                continue
            val = abs(sum(t*x for t,x in zip(v,y)))
            for q in MODULI:
                if not u%q and (scores[q] is None or scores[q]>val):
                    scores[q] = val
        assert scores == {q: item and item[0] for q,item in answers.items()}


def quartiles(pairs, h):
    # Endpoints are rationals divided by the common square root of h.
    def rounded(v):
        n, d = v.numerator*100000, v.denominator
        j = isqrt(n*n//(h*d*d))
        if 4*n*n >= (2*j+1)**2*h*d*d:
            j += 1
        return f'{j//100000}.{j%100000:05d}'
    bounds = [[rounded(x) for x in quantiles([pair[j] for pair in pairs],
                                               n=4,method='inclusive')]
              for j in (0,1)]
    if bounds[0] != bounds[1]:
        raise ArithmeticError('increase precision for quartiles')
    return bounds[0]


def main():
    self_test()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--top',type=int,default=20,choices=range(6,23))
    ap.add_argument('--precision',type=int,default=128)
    ap.add_argument('--samples',type=int,default=20)
    ap.add_argument('--bases',type=int,nargs='+',default=[10**6,10**10])
    ap.add_argument('--jsonl',help='Optional path for individual minima and witnesses')
    args = ap.parse_args()
    assert args.precision >= 100 and min(args.bases) >= 10**6 and args.samples >= 4
    ps = primes(isqrt(2*max(args.bases)+args.top+args.precision))
    out = open(args.jsonl,'w') if args.jsonl else None
    print(f'prec={args.precision}, samples per band={args.samples}')
    print('base h q    lowerQ     median     upperQ    [0.1,10]   min>err')
    for base in args.bases:
        bins = {}
        for i in range(1,args.samples+1):
            r = base + ((i*2654435769) % (1 << 32))*base//(1 << 32)
            for row in run(r,args.top,args.precision,ps):
                h,q = row['h'],row['q']
                if h < 6 or h%2:
                    continue
                if out:
                    print(json.dumps(row, separators=(',',':')),file=out)
                lo = max(0,row['num']-row['err_num'])*3**h
                hi = (row['num']+row['err_num'])*3**h
                d2 = (row['den']*q)**2*h
                inside = (10*lo)**2 >= d2 and hi**2 <= 100*d2
                outside = (10*hi)**2 < d2 or lo**2 > 100*d2
                if not (inside or outside):
                    raise ArithmeticError('increase precision at the cutoff')
                d = row['den']*q
                bins.setdefault((h,q),[]).append((Fraction(lo,d),Fraction(hi,d),inside))
        for (h,q), pairs in sorted(bins.items()):
            lo,mid,hi = quartiles(pairs,h)
            inside = sum(i for _,_,i in pairs)
            good = sum(x>0 for x,_,_ in pairs)
            print(f'{base:.0e} {h:2d} {q}  {lo:>9} {mid:>10} {hi:>10}'
                  f' {inside:9d} {good:10d}',flush=True)
    if out:
        out.close()


if __name__ == '__main__':
    main()
