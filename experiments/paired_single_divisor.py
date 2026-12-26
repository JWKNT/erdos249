"""Check the fixed-mask arithmetic of paired-single-divisor.md.

Run python3 -B experiments/paired_single_divisor.py. The strict pair and
finite P, H, N are from paired-disjoint.md Section 6. We use P=7 in
place of m/10 and reduced H and N. The short sample does not meet the
asymptotic progression length hypothesis. The summaries pool starts and
retain collisions, including repeated primes and hits shared with the
intact reference. They do not test uniformity at every start. All displayed
angle bounds include the infinite-tail error.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt, prod
from random import Random

from paired_band import interval_phi
from paired_power import PAIRS, a, check_partner, phi


X, M, L = 1 << 22, 23, 16
H, N, TOP = 140, 128, 64
SMALL = (2, 3, 5, 7)
PI, UNIT = prod(SMALL), 1 << TOP
FIRST, BLOCKS = 3573548, 8
G = 3684
PRIMES = [p for p in range(2, isqrt(4*X)+1)
          if all(p % q for q in range(2, isqrt(p)+1))]
# Numerator error in D_infinity(remote)-D_infinity(reference) after slot TOP.
# All eight bases are < 4X and each unmasked or masked V(x) is at most x.
TAIL = 8 * (4*X + TOP + 2)


def small_part(x):
    rest = x
    for p in SMALL:
        while rest % p == 0:
            rest //= p
    return x // rest


def make_mask():
    # alpha=3/10, beta=7/18, c=1. Select before inspecting any phase.
    pool = [p for p in PRIMES if X**3 < p**10 and p**18 <= X**7]
    assert PRIMES[-1]**18 > X**7
    rng = Random(249)
    selected = tuple(p for p in pool if rng.randrange(M) == 0)
    assert selected == (163, 347, 373)
    # 4.79 < sqrt(23) < 4.8 and hence floor(2^sqrt(23)) = 27.
    assert 479**2 < M*100**2 < 480**2
    assert 27**100 < 2**479 and 2**480 < 28**100
    parts = [d for d in range(1, 28) if small_part(d) == d]
    mask = {d*p: p for d in parts for p in selected}
    assert len(mask) == len(parts) * len(selected)
    # For a given input each selected prime can delete at most one summand.
    max_removed = max(map(phi, parts)) * sum(p - 1 for p in selected)
    return selected, mask, max_removed


def prime_factors(x):
    for p in PRIMES:
        if p*p > x:
            break
        if x % p == 0:
            power = 0
            while x % p == 0:
                x //= p
                power += 1
            yield p, power
    if x > 1:
        yield x, 1


def list_reader(selected, mask, max_removed):
    lo = 3*FIRST - 2
    hi = lo + 12*BLOCKS - 1 + (4*N-1)*3*H + G + TOP - 1
    totients = interval_phi(lo, hi)

    @lru_cache(None)
    def read(x):
        assert max(mask) < lo <= x <= hi < 4*X
        # Enumerate actual proper divisors and apply the mask to their indices.
        divisors = [(1, 1)]
        for p, e in prime_factors(x):
            powers = [(1, 1)] + [(p**k, (p - 1)*p**(k - 1)) for k in range(1, e + 1)]
            divisors = [(d*t, f*g) for d, f in divisors for t, g in powers]
        full = kept = 0
        removed = {}
        for d, f in divisors:
            if 1 < d < x and gcd(x // d, PI) == 1:
                assert x % d == 0 and d*SMALL[-1] < x
                full += f
                if d in mask:
                    removed[mask[d]] = (d, f)
                else:
                    kept += f
        totient = totients[x-lo]
        assert divisors[-1] == (x, totient)
        part = small_part(x)
        assert full + totient == phi(part)*(x // part) - int(part == 1)
        assert 0 <= full - kept == sum(f for _, f in removed.values()) <= max_removed
        hits = [p for p in selected if x % p == 0]
        expected = {p: (part*p, phi(part)*(p - 1)) for p in hits if part <= 27}
        assert removed == expected
        squares = sum(x % (p*p) == 0 for p in removed)
        return full, kept, totient, removed, len(hits) - len(removed), squares
    return read


def lists(t, index, read):
    """Return D of V, masked V and phi, all in units of 2^-TOP."""
    bases = [(t + (index + u)*3*H + v*G, (-1)**(u+v), u, v)
             for u in (0, 1) for v in (0, 1)]
    snapshots = {}
    active = []
    primes = []
    full = kept = totient = excluded = squares = 0
    for s in range(1, TOP + 1):
        for base, sign, u, v in bases:
            f, g, h, removed, skipped, sq = read(base + s)
            weight = sign << (TOP - s)
            full += weight * f
            kept += weight * g
            totient += weight * h
            excluded += skipped
            squares += sq
            for p, (d, value) in removed.items():
                primes.append(p)
                if 1 << s <= p:
                    active.append((u, v, s, d, weight * value))
        if s in (L, M, TOP):
            snapshots[s] = (full, kept, totient, tuple(active), tuple(primes),
                            excluded, squares)
    return snapshots


# Exact enclosures of first harmonics. Use Machin's formula once, then a
# fixed-point Taylor expansion on |angle| <= pi/4 for all individual phases.
SCALE = 1 << 52
PPM = 10**6


def scaled_tau():
    def atan_inv(q):
        return sum(Fraction((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(16))

    tau = 32*atan_inv(5) - 8*atan_inv(239)
    error = Fraction(40, 33 * 5**33)
    result = round(tau * SCALE)
    assert abs(tau*SCALE-result) + error*SCALE < 1
    return result


TAU = scaled_tau()


def transfer_factor():
    """Return exp(-lambda_1)*SCALE to within one unit by alternating sums."""
    z = -4*(Fraction(7, 18) - Fraction(3, 10))
    term = total = Fraction(SCALE)
    for k in range(1, 17):
        term *= z/k
        total += term
    result = round(total)
    assert abs(total-result) + abs(term*z/17) < 1
    return result


@lru_cache(32768)
def harmonic(x):
    """Each output coordinate differs from SCALE*e(x/UNIT) by < 48."""
    quarter = UNIT // 4
    k, rem = divmod(x + quarter//2, quarter)
    rem -= quarter//2
    z = (TAU*rem + UNIT//2) // UNIT
    assert abs(z) < SCALE
    re, im, term = SCALE, 0, SCALE
    for j in range(1, 20):
        term = term*z // (j*SCALE)
        if j % 2:
            im += term if j % 4 == 1 else -term
        else:
            re += term if j % 4 == 0 else -term
    # Argument rounding costs < 1 unit, Taylor's remainder < SCALE/20! < 1.
    # Each term loses < 2 units by induction from the division by j.
    return ((re, im), (-im, re), (-re, -im), (im, -re))[k % 4]


class Mean:
    def __init__(self):
        self.re = self.im = self.count = 0

    def add(self, x):
        re, im = harmonic(x % UNIT)
        self.re += re
        self.im += im
        self.count += 1

    def magnitude(self, tail=0, target=0):
        """Outward-rounded interval for the modulus in millionths."""
        length = isqrt((self.re - self.count*target)**2 + self.im**2)
        # Euclidean harmonic error < 2*48, plus 2*pi < 7 times the angle error.
        radius = self.count * (96 + bool(target) + (7*tail*SCALE + UNIT - 1)//UNIT)
        den = SCALE*self.count
        lo = max(0, (length - radius)*PPM // den)
        hi = ((length + 1 + radius)*PPM + den - 1)//den
        assert lo <= hi
        return lo, hi


def check():
    selected, mask, max_removed = make_mask()
    read = list_reader(selected, mask, max_removed)
    m, i, j, depth = PAIRS[-1]
    assert m == M == X.bit_length() and i - j == G and G % 12 == 0
    check_partner(X, depth, i, [j], 2*a(i)+a(i+1))
    assert 3*H % PI == 0 and H % 4 == 0
    indices = [0, 1, 2] + list(range(2*N, 4*N))
    bases = sorted(3*H*k + side*G for k in indices for side in (0, 1))
    assert min(y-x for x, y in zip(bases, bases[1:])) > TOP
    lengths = (L, M)
    events = {k: Counter() for k in lengths}
    slots = {k: Counter() for k in lengths}
    counts = {k: Counter() for k in lengths}
    maximum = {k: 0 for k in lengths}
    names = ("T", "T'", "T-U", "T'-U'", "E:T", "E:T'", "E:T'-U'", "E:U", "E:U'")
    means = {(k, ref): {key: Mean() for key in names} for k in lengths for ref in (0, 1)}
    deletion = {k: Mean() for k in lengths}
    single = {k: Mean() for k in lengths}
    for n in range(FIRST, FIRST + 4*BLOCKS, 4):
        assert 852*X <= 1000*n <= 878*X
        for index in indices:
            start = n + index*H
            assert start % 4 == 0 and 85*X <= 100*start <= 88*X - 800
            for time in (start, start+8):
                level = depth + 3*time + 2 - j
                assert level+3 <= j-1-depth < i-1-depth <= 2*level+2
        for offset in range(12):
            t = 3*n - 3 + offset
            refs = [lists(t, ref, read) for ref in (0, 1)]
            for r in range(N, 2*N):
                remote = lists(t, 2*r, read)
                full_top, kept_top, phi_top = remote[TOP][:3]
                for k in lengths:
                    f, g, _, active, hits, excluded, squares = remote[k]
                    A, B = len(active), len(hits) - len(active)
                    events[k][A, B] += 1
                    delta = f - g
                    deletion[k].add(-delta)
                    one = (A, B) == (1, 0)
                    if one:
                        u, v, s, d, signed = active[0]
                        assert signed == delta == (-1)**(u+v) * (phi(d) << (TOP-s))
                        slots[k][u, v, s] += 1
                        single[k].add(delta)
                    counts[k]["repeated-prime rows"] += len(set(hits)) != len(hits)
                    counts[k]["over-cutoff occurrences"] += excluded
                    counts[k]["prime-square deletions"] += squares
                    # The untouched reference cancels in U'-U. Beyond TOP the
                    # deleted terms are bounded even when several primes hit.
                    change = (full_top - kept_top) - delta
                    maximum[k] = max(maximum[k], abs(change))
                    assert abs(change) <= 4*max_removed*((1 << (TOP-k)) - 1)
                    for ref, reference in enumerate(refs):
                        # Deliberately keep the whole reference even on a mask hit.
                        base = reference[M][0]
                        base_top, _, base_phi = reference[TOP][:3]
                        if set(hits).intersection(reference[M][4]):
                            counts[k]["row/ref pairs sharing a mask hit"] += 1
                        T, Tp = f - base, g - base
                        U = T - (full_top - base_top)
                        Up = Tp - (kept_top - base_top)
                        assert T - Tp == delta and Up - U == change
                        assert T - U == base_phi - phi_top
                        stats = means[k, ref]
                        for key, angle in zip(names, (T, Tp, T-U, Tp-Up)):
                            stats[key].add(angle)
                        if one:
                            for key, angle in zip(names[4:], (T, Tp, Tp-Up, U, Up)):
                                stats[key].add(angle)

    print("starts rows/start top selected mask-size", BLOCKS*12, N, TOP, selected, len(mask))
    print("unique arguments", read.cache_info().misses)
    print("Harmonic magnitudes in millionths, E means (A,B)=(1,0).")
    print("Transfer residual uses (3) with W=e(-T), k=1, lambda_1=16/45.")
    for k in lengths:
        assert sum(events[k].values()) == BLOCKS*12*N
        assert events[k][1, 0] == sum(slots[k].values()) == single[k].count
        assert single[k].count == {L: 1897, M: 1572}[k]
        assert len(counts[k]) == 4 and min(counts[k].values()) > 0
        print("K", k, "rows by (A,B)", dict(sorted(events[k].items())))
        print("exceptions", dict(counts[k]))
        print("single by (u,v) then slots 1..8",
              {(u, v): [slots[k][u, v, s] for s in range(1, 9)]
               for u in (0, 1) for v in (0, 1)})
        upper = maximum[k] + 4*max_removed
        print("max |U'-U| <=", upper, "/", UNIT)
        print("all T'-T", deletion[k].magnitude(), "E:T-T'", single[k].magnitude())
        print("transfer residual", deletion[k].magnitude(target=transfer_factor()))
        for ref in (0, 1):
            stats = means[k, ref]
            print("ref", ref, {key: mean.magnitude(TAIL if "U" in key else 0)
                               for key, mean in stats.items()})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check()
