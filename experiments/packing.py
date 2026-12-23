"""Minimum cyclic gap among all binary subset sums. Run with Python 3."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from certificate import numerator, totients, transform


def candidates(j, q, d):
    """Enumerate 0 < u < 2**j, r = u*q mod d, |r| <= 2*d/2**j."""
    n = 1 << j
    radius = 2*d//n
    a, b, c, e = transform(d, q % d, j)
    x, y = a*d+b*(q % d), c*d+e*(q % d)
    assert (b*q-x) % d == (e*q-y) % d == 0
    assert abs(b*y-e*x) == d
    imax = (n*abs(y)+radius*abs(e))//d
    lmax = (n*abs(x)+radius*abs(b))//d
    for i in range(-imax, imax+1):
        for l in range(-lmax, lmax+1):
            u = i*b+l*e
            if 0 < u < n:
                r = i*x+l*y
                if abs(r) <= radius:
                    yield u, r


def endpoints(u, r, last):
    """Min and max of the integer error over all signed lifts of u."""
    j = len(last)
    first_one = (u & -u).bit_length()-1
    last_zero = ((1 << j)-1-u).bit_length()-1
    spread = sum(last[first_one+1:last_zero+1])
    # Floor each finite tail at fixed precision. The final error is
    # <j/scale < 1/2, and the target is known to be integral.
    scale = 1 << (2*j).bit_length()
    total = tail = 0
    bits = u.to_bytes((j+7)//8, 'little')
    for i in range(j-2, -1, -1):
        tail = (scale*last[i+1]+tail)//2
        if bits[i//8] >> (i % 8) & 1:
            total += tail
    unit = 1 << (j-1)
    low = (r*scale-total*unit+unit*(scale//2))//(unit*scale)
    return low, low+spread


def minimum(k, j):
    n = 1 << j
    a = [v//2 for v in totients(2*k+j+2)[k+3:]]
    q = numerator([0]+a)
    d = 1 << (k+j-1)
    unit = (1 << k)//n
    assert sum(a[k+1:]) < unit
    best = None
    count = 0
    for u, r in candidates(j, q, d):
        count += 1
        low, high = endpoints(u, r, a[k:])
        assert low <= high
        # We only use the two extremal signed lifts when they certify
        # a single sign for the entire interval of possible errors.
        assert low >= 0 or high <= 0
        gap = max(low, -high)
        if best is None or gap < best:
            best = gap
    assert best is not None and best <= unit
    return best, count


def self_test():
    # Independently compute totients by gcd and sort all subset sums.
    from math import gcd
    for k in (35, 49, 78, 101):
        for j in range(1, 13):
            a = [sum(gcd(t, i) == 1 for i in range(1, t+1))//2
                 for t in range(k+3, 2*k+j+3)]
            vals = [0]
            for i in range(j):
                w = sum(a[i+b] << (k-b) for b in range(1, k+1))
                vals += [(v+w) % (1 << k) for v in vals]
            vals.sort()
            gaps = (b-a for a, b in zip(vals, vals[1:]+[vals[0]+(1 << k)]))
            assert minimum(k, j)[0] == min(gaps)


if __name__ == '__main__':
    self_test()
    print('K j candidates cyclic_gap ratio_to_mean')
    for exponent in range(7, 21):
        k = 1 << exponent
        j = k-(k*k-1).bit_length()-4
        gap, count = minimum(k, j)
        unit = 1 << (k-j)
        print(k, j, count, gap, f'{gap/unit:.8f}', flush=True)
        assert unit <= 16*gap <= 16*unit
