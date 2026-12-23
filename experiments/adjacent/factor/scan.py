"""Test a prescribed bit on the two sides of each large-factor prime.
Run with assertions enabled. Uses exact integer floor sums throughout.
"""
from array import array
from math import gcd, isqrt

Q = 1 << 80
BITS = 128


def values(lo, hi):
    # Remnant after division by every prime through sqrt(hi).
    phi = array('I', range(lo, hi+1))
    rem = array('I', phi)
    root = isqrt(hi)
    prime = bytearray(b'\1')*(root+1)
    for d in range(2, root+1):
        if not prime[d]:
            continue
        for i in range(d*d, root+1, d):
            prime[i] = 0
        for i in range(-lo % d, len(phi), d):
            phi[i] -= phi[i]//d
            while not rem[i] % d:
                rem[i] //= d
    for i, r in enumerate(rem):
        if r > 1:
            phi[i] -= phi[i]//r
        phi[i] //= 2
    return phi, rem


def floors(n, y, a, b):
    """Sum floor((ai+b)/y) over 0<=i<n."""
    result = 0
    while True:
        v, a = divmod(a, y)
        w, b = divmod(b, y)
        result += (n-1)*n//2*v + n*w
        if a*n+b < y:
            return result
        n, b = divmod(a*n+b, y)
        a, y = y, a


def possible(x, y, bound, cap):
    # Is there an odd A and any B in [1,cap] with |Ax-By|<=bound?
    assert 0 < bound < min(x, y//2)
    top = min(cap, (cap*y+bound)//x)
    n = (top+1)//2
    return floors(n, y, 2*x, x+bound) != floors(n, y, 2*x, x-bound-1)


def hit(x, y, num, den, limit):
    # Q*s is in [x,x+2) at p, and analogously at the neighbor.
    err = 2*limit
    upper = (Q*num)//den + err
    lower = (Q*num-1)//den - err
    if not possible(x, y, upper, limit):
        return False
    assert possible(x, y, lower, limit)
    return True


def minimum(x, y, num, den, limit):
    lo, hi = 0, limit
    while hi-lo > 1:
        mid = (lo+hi)//2
        if hit(x, y, num, den, mid):
            hi = mid
        else:
            lo = mid
    # At least one coordinate must equal the first successful height.
    for A, B in [(hi, (hi*x+y//2)//y), ((hi*y+x//2)//x, hi)]:
        if 1 <= min(A, B) and max(A, B) == hi and A % 2:
            if den*(abs(A*x-B*y)+2*hi) < Q*num:
                assert gcd(A, B) == 1
                return A, B
    raise AssertionError("missing minimum")


def trial(n):
    f, d = n, 2
    while d*d <= n:
        if not n % d:
            f -= f//d
            while not n % d:
                n //= d
        d += 1
    return (f-f//n if n > 1 else f)//2


def certify(j, m, p, side, A, B):
    X, F = 1 << j, 1 << m
    K = next(k for k in range(X, 21*X//20+1)
             if (p-k) % 4 == 3 and 2*trial(p-k) == p-k-1
             and not trial(p+side-k) % 2)
    assert K+3 <= p-K-1 and p-K+1 <= 2*K+2
    assert (A*trial(p-K) - B*trial(p+side-K)) % 2
    label = sum((A*trial(p-i)-B*trial(p+side-i)) << i for i in range(m))
    assert label % F == F//2
    err = sum((A*trial(p+i)-B*trial(p+side+i)) << (BITS-i)
              for i in range(1, BITS+1))
    assert j*(abs(err)+(A+B)*(1 << 26)) < (F << BITS)
    return K, err / (1 << BITS)


def run(j, on_failure=None):
    X = 1 << j
    low, high = (246*X+99)//100, 251*X//100
    start = low-6
    phi, rem = values(start, high+1+BITS)
    assert high+2+BITS < 2**26*2 and 2**26*Q < 1 << BITS
    rows = {m: [0]*7 for m in range(1, 7)}
    best = {}
    next_tail = 0
    for i in range(len(phi)-1, 5, -1):
        p = start+i
        x = (next_tail+phi[i+1]*Q)//2 if i+1 < len(phi) else 0
        if low <= p <= high and rem[i] == p:
            m = ((p-1) & (1-p)).bit_length()-1
            if m <= 6:
                F = 1 << m
                q = rem[i-1]
                cap = int(p**0.61)
                # The approximate root is only a guess, certify it.
                assert cap**100 < p**61 < (cap+1)**100
                if (q > cap and phi[i+1] % F == 0
                        and all(phi[i-k] % F == 0 for k in range(1, m+1))):
                    assert phi[i] % F == F//2 and (p-1) % q == 0
                    counts = rows[m]
                    counts[0] += 1
                    mask = tight = 0
                    for bit, side, y in [(1, -1, (x+Q*phi[i])//2),
                                         (2, 1, next_tail)]:
                        if hit(x, y, phi[i], cap, cap-1):
                            mask |= bit
                        if hit(x, y, F, j, cap-1):
                            tight |= bit
                            A, B = minimum(x, y, F, j, cap-1)
                            val = (max(A, B), p, side, A, B)
                            best[m] = min(val, best.get(m, val))
                    if mask:
                        counts[mask] += 1
                    elif on_failure is not None:
                        on_failure(j, m, p, cap, phi[i], phi[i+1], x, next_tail)
                    if tight:
                        counts[3+tight] += 1
        next_tail = x
    for m, counts in rows.items():
        if m in best:
            h, p, side, A, B = best[m]
            assert A > B and A % 2 and gcd(A, B) == 1
            if side < 0:
                assert B*1182720 < 664591*(2*A-B)
            else:
                assert A < 2*B
            K, err = certify(j, m, p, side, A, B)
        else:
            h = p = side = A = B = K = err = 0
        print(j, m, *counts, h, p, side, A, B, K, err, sep='\t', flush=True)


if __name__ == '__main__':
    print('j\tm\tprimes\tleft\tright\tboth\ttight_left\ttight_right\ttight_both'
          '\theight\tp\tside\tA\tB\tK\terror')
    for exponent in range(11, 26):
        run(exponent)
