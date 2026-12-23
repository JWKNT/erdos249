"""Check signed-digit witnesses and certify a lower bound on the required width.

Only standard Python. The witness search is not used. The Euclidean search
in certificate.transform only proposes r; its last-step bound is checked
from exact integers independently of that search.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from certificate import transform


def phi_by_divisor_sum(limit):
    # Summing phi over all divisors of n gives n.
    phi = list(range(limit + 1))
    for d in range(1, limit + 1):
        value = phi[d]
        for j in range(2*d, limit+1, d):
            phi[j] -= value
    return phi


def verify(record, phi):
    k, m, start, y = (record[t] for t in ('k', 'm', 'B', 'y'))
    if (start != k+3 or m != len(y) or k < 1 or not m or
            any(type(c) != int or abs(c) > 1 for c in y)):
        raise ValueError('invalid record')
    a = [phi[start+i]//2 for i in range(m+k)]
    f0 = sum(c*v for c, v in zip(y, a))
    cost = sum(abs(c)*(start+i+k+2) for i, c in enumerate(y))
    if f0 % 2 != 1 or f0 != record['pairing'] or cost != record['cost']:
        raise ValueError('incorrect pairing or cost')

    # Start at the last column, then form each preceding block by
    # dropping the final term, halving, and prepending one term.
    block = 0
    for v in a[m:m+k]:
        block = 2*block+v
    total = y[-1]*block
    for i in range(m-2, -1, -1):
        half, bit = divmod(block-a[i+k+1], 2)
        if bit:
            raise ValueError('inexact block update')
        block = half + (a[i+1] << (k-1))
        total += y[i]*block
    if total:
        raise ValueError('weighted cancellation failed')
    return f0, cost


def lower_bound(k, phi):
    # z_B = sum_{j>=0} a_(B+j) / 2^(j+1); enclose its fractional part.
    B, L = k+3, 2*k+96
    carry = 0
    digits = bytearray((L+7)//8)
    for j in range(L):
        carry += phi[B+L-1-j]//2
        digits[j//8] |= (carry & 1) << (j%8)
        carry >>= 1
    t = int.from_bytes(digits, 'little')
    unit = 1 << L
    tail = B+L+2  # upper bound after multiplication by 2^L

    # Find an odd positive r on the scale 2^k / k^2.
    depth = max(1, k - 2*k.bit_length() - 4)
    a, b, c, d = transform(unit, t, depth)
    best = 1
    for r in (abs(b), abs(d), abs(b-d), abs(b+d)):
        if r % 2 != 1:
            continue
        residue = (r*t) % unit
        err = min(residue, unit-residue) + r*tail
        # Every ternary witness of width <= m would require
        # 1/2 <= (2^m-1)*err/2^L + r*m*(2k+4+m)/2^(k+2).
        lo, hi = 0, k+1
        while hi-lo > 1:
            m = (lo+hi)//2
            bound = ((err << m) - err) + ((r*m*(2*k+4+m)) << (L-k-2))
            if 2*bound < unit:
                lo = m
            else:
                hi = m
        best = max(best, lo+1)
    return best


def main():
    records = sorted((json.loads(p.read_text()) for p in
                      (ROOT/'scalar').glob('*.json')), key=lambda x: x['k'])
    if not records:
        raise ValueError('no certificates')
    limit = max(max(r['B']+r['k']+r['m'], r['B']+2*r['k']+96)
                for r in records)
    phi = phi_by_divisor_sum(limit)
    print('    K   width>=  width<=  peak    pairing          cost  nonzero')
    for record in records:
        k, m = record['k'], record['m']
        f, cost = verify(record, phi)
        bound = lower_bound(k, phi)
        if bound > m:
            raise ValueError('inconsistent bounds')
        print(f'{k:5} {bound:9} {m:8} {1:5} {f:10} {cost:13} '
              f'{sum(map(abs,record["y"])):8}')


if __name__ == '__main__':
    main()
