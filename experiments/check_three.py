"""Independent exclusion check for exact heights at widths three and four.

Use the original integer kernel and interval intersection in its first coordinate.
"""
from itertools import product
from math import prod
from flint import fmpz_mat as Mat
from three import scan, totients


def excludes(a, v, height, odd):
    """Return True if every vector of this parity has peak at least height."""
    col = Mat([[x] for x in v])
    red, change = col.hnf(transform=True)
    assert change*col == red and abs(change.det()) == 1
    assert red[0, 0] and not any(red.entries()[1:])
    ker = Mat(change.tolist()[1:])
    b, tr = ker.lll(transform=True)
    assert abs(tr.det()) == 1 and tr*ker == b
    inv = b.transpose()*(b*b.transpose()).inv()
    rows = [tuple(map(int, r)) for r in b.tolist()]
    radius = height-1
    bounds = [int((radius*sum(abs(inv[i,j]) for i in range(len(a)))).floor())
              for j in range(1, len(rows))]
    assert prod(2*r+1 for r in bounds) < 1000000
    for coord in product(*(range(-r, r+1) for r in bounds)):
        rest = [sum(t*x for t, x in zip(coord, c)) for c in zip(*rows[1:])]
        # Intersect coordinate bounds for the remaining integer multiplier.
        lo, hi = None, None
        for c, x in zip(rows[0], rest):
            if not c:
                if abs(x) > radius:
                    break
                continue
            if c < 0:
                c, x = -c, -x
            lower, upper = -((radius+x)//c), (radius-x)//c
            lo = lower if lo is None else max(lo, lower)
            hi = upper if hi is None else min(hi, upper)
        else:
            for z in range(lo, min(hi,lo+1)+1):
                y = [x+z*c for x, c in zip(rest, rows[0])]
                assert max(map(abs, y)) <= radius
                if sum(x*b for x, b in zip(y, a)) % 2 == odd and (odd or y[0] % 2):
                    return False
    return True


if __name__ == '__main__':
    phi = totients(8300)
    count = 0
    for d, three, four in scan(phi, 4096):
        for h, obj in ((3, three), (4, four)):
            a = [phi[d+i]//2 for i in range(h)]
            v = [sum((phi[d+i+j]//2) << (d-j) for j in range(1, d+1))
                 for i in range(h)]
            for odd, key in enumerate(('even', 'odd')):
                low, high, y = obj[key]
                assert low == high == max(map(abs, y))
                assert sum(x*b for x, b in zip(y, a)) % 2 == odd and (odd or y[0] % 2)
                assert sum(x*b for x, b in zip(y, v)) == 0
                assert excludes(a, v, low, odd)
                count += 1
    print(count, 'exact minima independently checked')
