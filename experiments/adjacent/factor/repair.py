"""Determine the minimum height or bit needed at every first-test failure."""
import io
from contextlib import redirect_stdout
from pathlib import Path
from math import gcd

from scan import Q, hit, minimum, run, trial


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def first_bit(p, side, A, B):
    label = 0
    for k in range(64):
        label += (A*trial(p-k)-B*trial(p+side-k)) << k
        if (label >> k) & 1:
            return k+1
    raise AssertionError('more bits needed')


def repair(x, y, a, N):
    assert a*Q*2 < N*min(x, y) and max(x, y)+2 < a*Q
    assert not hit(x, y, a, N, N-1)
    # Exchange coordinates. The unique primitive vector has odd second weight.
    v, u = minimum(y, x, a, N, N-1)
    assert u % 2 == 0 and v % 2 == 1 and gcd(u, v) == 1
    r = u*x-v*y
    dr = 2*max(u, v)
    assert dr < abs(r) and (abs(r)+dr)*N < a*Q
    assert u*a*Q <= y*N and v*a*Q <= x*N
    # A must exceed (s_neighbor - u*E)/|r_true| strictly.
    lower = (y*N-u*a*Q)//((abs(r)+dr)*N)
    upper = ((y+2)*N-u*a*Q)//((abs(r)-dr)*N)
    sign = -1 if r > 0 else 1
    residue = (sign*pow(v, -1, u)) % u
    A = lower+1+(residue-lower-1) % u
    assert A > upper
    B = (A*v-sign)//u
    H = max(A, B)
    assert A*v-B*u == sign and min(A, B) > 0 and A % 2
    assert H >= N and (abs(A*x-B*y)+2*H)*N < Q*a
    # Verify the height with two independent floor-sum decisions.
    assert hit(x, y, a, N, H) and not hit(x, y, a, N, H-1)
    return u, v, A, B


rows = []


def collect(j, m, p, N, a, b, x, right):
    left = (x+Q*a)//2
    u, v, A, B = repair(x, left, a, N)
    U, V, C, D = repair(x, right, a, N)
    dl, dr = 2*u-v, 2*V-U
    det = dl*V*b-dr*v*a
    assert 0 < dl < N and 0 < dr*a < b*N
    assert det and det % (1 << m) == 0
    kl, kr = first_bit(p, -1, u, v), first_bit(p, 1, U, V)
    k = min(kl, kr)
    assert m < k <= valuation(det)+1
    H = min(max(A, B), max(C, D))
    assert H < N*2*p//(1 << m)
    rows.append((j, m, p, N, u, v, A, B, U, V, C, D, kl, kr, det, H, k))


if __name__ == '__main__':
    original = io.StringIO()
    with redirect_stdout(original):
        for j in range(11, 26):
            run(j, collect)
    expected = Path(__file__).with_name('scan.tsv').read_text().split('\n', 1)[1]
    assert original.getvalue() == expected and len(rows) == 1693
    print('j m p N uL vL AL BL uR vR AR BR kL kR det H k'.replace(' ', '\t'))
    for row in sorted(rows):
        print(*row, sep='\t')
