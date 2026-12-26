"""Integer checks of shifted residues at all starts on the seven strict pairs.

The finite gaps can have several exceptional offsets. Apply the extra
unit-divisor rule at *each* such offset. The asymptotic gaps need at most one.
Run python3 -B experiments/paired_typical.py from the repository root.
"""
from collections import deque
from math import isqrt

from paired_band import interval_phi, mobius
from paired_power import PAIRS, a, check_partner


def divisor_sums(lo, hi, D, primes):
    """Compute sums over proper divisors independently of the full-site sieve."""
    remaining = []
    for n in range(lo, hi+1):
        remaining.append(n//(n & -n))
    endpoint = [1]*len(remaining)
    subtotal = [0]*len(remaining)

    def append(j, p, power):
        # For r -> r*p^e, all old proper divisors can use every new power.
        # The old endpoint is allowed only up to p^(e-1).
        subtotal[j] = power*subtotal[j] + (power//p)*endpoint[j]
        endpoint[j] *= power-power//p

    for p in primes:
        if p > isqrt(hi):
            break
        if p == 2:
            continue
        for j in range(-lo % p, len(remaining), p):
            power = 1
            while remaining[j] % p == 0:
                remaining[j] //= p
                power *= p
            append(j, p, power)
    for j, q in enumerate(remaining):
        if q > 1:
            append(j, q, q)
        n = lo+j
        d = n & -n
        if n % D:
            assert d < D and d < n
            subtotal[j] -= 1
        subtotal[j] *= max(1, d//2)
        assert subtotal[j] >= 0
    return subtotal


def scan(m, center, partner, K, mu, primes):
    X = 1 << (m-1)
    G = center-partner
    g, D = G//3, G & -G
    assert G == 3*g and g % 4 == 0 and 0 < g <= X//40
    check_partner(X, K, center, [partner], 2*a(center)+a(center+1))
    J = 12*((2*m+11)//12)
    mod = 1 << (J+3)
    start = 4*((85*X+399)//400)
    end = 88*X//100
    stop = end-J-2
    for n in (start, end):
        depth = K+3*n+2-partner
        assert depth+3 <= partner-1-K < center-1-K <= 2*depth+2
    lo, hi = 3*start-2, 3*end+G+J+12
    tot = interval_phi(lo, hi)
    proper = divisor_sums(lo, hi, D, primes)
    diffs = [tot[j+G]-tot[j] for j in range(len(tot)-G)]
    sums = [proper[j+G]-proper[j] for j in range(len(proper)-G)]
    assert all(x+y == (G if (lo+j) % 2 else G//2)
               for j, (x, y) in enumerate(zip(diffs, sums)))

    def hits(n):
        width = m+10
        total = 0
        for j in range(3*n-2-lo, 3*n+width-lo+1):
            total = 2*total + diffs[j]
        correction = sum((mu[n+h]-mu[n+g+h]) << (width-3*h)
                         for h in range(width//3+1))
        return any(((w*total+correction+(1 << (width-1))) >> width) % 8
                   in (3, 4, 5) for w in (-8, -2, 1, 2, 3))

    times = deque(n for n in range(start, end+1) if hits(n))
    count = outside = corrected = largest_delay = 0
    last = None
    for n in range(start, stop+1, 4):
        count += 1
        at = 3*n-lo
        value = 0
        for i in range(-2, J+1):
            value = 2*value+sums[at+i]
        residue = (value+mod//2) % mod-mod//2
        if last is not None:
            boundary = 0
            for i in range(J-11, J+1):
                boundary = 2*boundary+diffs[at+i]-(G if i % 2 else G//2)
            assert (residue-(last << 12)+boundary) % mod == 0
        last = residue
        corrected += ((2-3*n) % D <= J+2)
        if abs(residue) > 4*X:
            outside += 1
            while times and times[0] < n:
                times.popleft()
            assert times and times[0] <= n+J+2
            largest_delay = max(largest_delay, times[0]-n)
    print(m, g, J, count, corrected, outside, largest_delay, flush=True)
    return count, corrected, outside


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    mu, primes = mobius(1 << 22)
    print("m g J starts adjusted outside max-delay")
    rows = [scan(*case, mu, primes) for case in PAIRS]
    print("totals", *(sum(column) for column in zip(*rows)))
